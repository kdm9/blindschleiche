# Copyright (c) 2022 Dr. K. D. Murray/Gekkonid Consulting <spam@gekkonid.com>
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at http://mozilla.org/MPL/2.0/.

"""Piece-wise tar archive verifier and builder.

Scans tar chunks in a directory, verifies each member against disk,
moves verified regular files and symlinks to trash, then archives
any remaining files as a new chunk.
"""

import argparse
import os
import re
import stat
import sys
import tarfile
import tempfile
import time


CHUNK_RE = re.compile(r'^chunk_(\d+)\.tar$')
CHUNK_FMT = 'chunk_{:04d}.tar'
TMP_PREFIX = '.tmp_chunk_'
COPY_BUFSIZE = 64 * 1024
PAX_FORMAT = tarfile.PAX_FORMAT
SIZE_SUFFIXES = {
    'K': 1024,
    'M': 1024 ** 2,
    'G': 1024 ** 3,
    'T': 1024 ** 4,
}


def parse_size(s):
    s = s.strip().upper()
    if s[-1] in SIZE_SUFFIXES:
        return int(float(s[:-1]) * SIZE_SUFFIXES[s[-1]])
    return int(s)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description='Verify tar chunks against disk and archive remaining files.'
    )
    parser.add_argument(
        '-f', '--file', dest='tar_dir', required=True,
        help='Directory of tar chunk files'
    )
    parser.add_argument(
        '-t', '--trash', required=True,
        help='Trash directory for verified files'
    )
    parser.add_argument(
        '--timeout', type=float, metavar='SECS',
        help='Exit with code 2 after this many seconds'
    )
    parser.add_argument(
        '--max-chunk-size', type=parse_size, metavar='SIZE',
        help='Maximum size per tar chunk (e.g. 10G, 500M, 1T). '
             'Files larger than this get their own chunk.'
    )
    parser.add_argument(
        '--no-prefix', action='store_true',
        help='Store members relative to the parent of each input directory, '
             'so each input directory\'s basename is the root of the tar '
             '(e.g. input /x/test gives members test/a/1, not x/test/a/1). '
             'Input directory basenames must be unique.'
    )
    parser.add_argument(
        'input', nargs='+',
        help='Input directories to archive'
    )
    return parser.parse_args(argv)


def _normalise_member_name(member_name):
    name = member_name
    while name.startswith('./'):
        name = name[2:]
    return name.rstrip('/')


def resolve_disk_path(member_name, input_dirs, no_prefix=False):
    if no_prefix:
        name = _normalise_member_name(member_name)
        if not name or name.startswith('/'):
            return None
        root = name.split('/', 1)[0]
        for d in input_dirs:
            nd = d.rstrip('/')
            if root == os.path.basename(nd):
                return os.path.join(os.path.dirname(nd), name)
        return None
    abs_path = '/' + member_name
    for d in input_dirs:
        nd = d.rstrip('/')
        if abs_path == nd or abs_path.startswith(nd + '/'):
            return abs_path
    return None


def stream_compare(fh_a, fh_b, bufsize=COPY_BUFSIZE):
    while True:
        a = fh_a.read(bufsize)
        b = fh_b.read(bufsize)
        if a != b:
            return False
        if not a:
            return True


def verify_member(tf, member, disk_path):
    try:
        lst = os.lstat(disk_path)
    except OSError:
        return False

    if member.isfile():
        if not stat.S_ISREG(lst.st_mode):
            return False
        if lst.st_size != member.size:
            return False
        if int(lst.st_mtime) != int(member.mtime):
            return False
        if member.size == 0:
            return True
        fh_tar = tf.extractfile(member)
        if fh_tar is None:
            return False
        try:
            with open(disk_path, 'rb') as fh_disk:
                return stream_compare(fh_tar, fh_disk)
        except (OSError, tarfile.TarError):
            # tarfile.ReadError here means the chunk is truncated
            return False

    if member.issym():
        if not stat.S_ISLNK(lst.st_mode):
            return False
        return os.readlink(disk_path) == member.linkname

    if member.isdir():
        return stat.S_ISDIR(lst.st_mode)

    return False


def move_to_trash(src, trash_dir):
    rel = src.lstrip('/')
    dst = os.path.join(trash_dir, rel)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    base = dst
    counter = 0
    while os.path.lexists(dst):
        counter += 1
        dst = f'{base}.{counter}'
    os.rename(src, dst)


def timeout_exceeded(timeout, start_time):
    if timeout is None:
        return False
    return time.monotonic() - start_time >= timeout


def next_chunk_number(tar_dir):
    max_num = -1
    if os.path.isdir(tar_dir):
        for entry in os.listdir(tar_dir):
            m = CHUNK_RE.match(entry)
            if m:
                num = int(m.group(1))
                if num > max_num:
                    max_num = num
    return max_num + 1


def get_chunks(tar_dir):
    n = -1
    if not os.path.isdir(tar_dir):
        return
    chunks = []
    for entry in os.listdir(tar_dir):
        if not entry.endswith(".tar"):
            continue
        # partially-written chunk from an interrupted run; never complete
        if entry.startswith(TMP_PREFIX):
            continue
        m = CHUNK_RE.match(entry)
        if m:
            chunks.append((int(m.group(1)), entry))
        else:
            chunks.append((n, entry))
            n -= 1
    chunks.sort()
    for _, name in chunks:
        yield os.path.join(tar_dir, name)


def prune_excluded(dirpath, dirnames, excluded_real):
    to_remove = []
    for d in dirnames:
        full = os.path.join(dirpath, d)
        try:
            real = os.path.realpath(full)
        except OSError:
            continue
        if real in excluded_real:
            to_remove.append(d)
    for d in to_remove:
        dirnames.remove(d)


def make_arcname(full_path, input_dir, no_prefix=False):
    if no_prefix:
        parent = os.path.dirname(input_dir.rstrip('/'))
        return os.path.relpath(full_path, parent)
    return full_path.lstrip('/')


def iter_members(tf, chunk_path):
    """Yield members of tf, stopping with a warning if the chunk is corrupt
    or truncated (e.g. written by a run that was killed)."""
    while True:
        try:
            member = tf.next()
        except (tarfile.TarError, OSError) as e:
            print(f'warning: stopped reading damaged chunk {chunk_path}: {e}',
                  file=sys.stderr)
            return
        if member is None:
            return
        yield member


def _complete_prefix_length(path):
    """Return (byte length, member count) of the longest prefix of the tar at
    path made of whole members.

    Walks headers forward from the start: tarfile seeks over member data, so
    this costs one 512-byte read per member, not a read of the whole file.
    (Scanning backwards is not reliable, because a member that is itself an
    uncompressed tar has headers on the same 512-byte grid.)
    """
    file_size = os.path.getsize(path)
    end = 0
    n = 0
    with open(path, 'rb') as fh:
        try:
            tf = tarfile.open(fileobj=fh, mode='r:')
        except (tarfile.TarError, OSError):
            return 0, 0
        while True:
            try:
                member = tf.next()
            except (tarfile.TarError, OSError):
                break
            if member is None:
                break
            data_end = member.offset_data
            if member.isreg():
                data_end += -(-member.size // tarfile.BLOCKSIZE) * tarfile.BLOCKSIZE
            if data_end > file_size:
                break
            end = data_end
            n += 1
    return end, n


def salvage_tmp_chunks(tar_dir):
    """Turn temp chunks left by an interrupted run into real chunks.

    Each temp chunk is cut back to its last whole member, ended with the two
    zero blocks that mark the end of a tar, and renamed to the next chunk
    number. Temp chunks with no whole member are deleted. This never loses
    data: files are only moved to trash after phase 1 verifies them against
    the salvaged chunk.

    Not safe while another tarverify is writing to the same tar_dir.
    """
    if not os.path.isdir(tar_dir):
        return
    tmps = sorted(e for e in os.listdir(tar_dir)
                  if e.startswith(TMP_PREFIX) and e.endswith('.tar'))
    for entry in tmps:
        path = os.path.join(tar_dir, entry)
        end, n = _complete_prefix_length(path)
        if n == 0:
            print("SALVAGE_EMPTY", path)
            os.unlink(path)
            continue
        with open(path, 'r+b') as fh:
            fh.truncate(end)
            fh.seek(end)
            fh.write(b'\0' * (2 * tarfile.BLOCKSIZE))
            fh.flush()
            os.fsync(fh.fileno())
        final = os.path.join(tar_dir, CHUNK_FMT.format(next_chunk_number(tar_dir)))
        os.rename(path, final)
        print("SALVAGE", path, "->", final, f"({n} members)")


def phase1_verify(tar_dir, trash_dir, input_dirs, timeout, start_time,
                  no_prefix=False):
    for chunk_path in get_chunks(tar_dir):
        try:
            tf = tarfile.open(chunk_path, 'r')
        except (tarfile.TarError, OSError):
            continue
        try:
            for member in iter_members(tf, chunk_path):
                if timeout_exceeded(timeout, start_time):
                    return False

                disk_path = resolve_disk_path(member.name, input_dirs, no_prefix)
                if disk_path is None:
                    continue
                if not os.path.lexists(disk_path):
                    continue
                if verify_member(tf, member, disk_path):
                    if member.isfile() or member.issym():
                        print("VERIFY", member.name)
                        move_to_trash(disk_path, trash_dir)
                else:
                    print("FAIL_VERIFY", member.name)
        finally:
            tf.close()
    return True


def phase2_append(tar_dir, trash_dir, input_dirs, timeout, start_time,
                  max_chunk_size=None, no_prefix=False):
    excluded_real = set()
    for d in (trash_dir, tar_dir):
        try:
            excluded_real.add(os.path.realpath(d))
        except OSError:
            pass

    chunk_num = next_chunk_number(tar_dir)
    os.makedirs(tar_dir, exist_ok=True)

    any_added = False
    current_size = 0
    tf, tmp_path = _open_temp_tar(tar_dir)

    def _split_if_needed(file_size):
        nonlocal tf, tmp_path, chunk_num, current_size
        if not max_chunk_size:
            return
        if current_size > 0 and current_size + file_size + 512 > max_chunk_size:
            _flush_chunk(tf, tmp_path, current_size, tar_dir, chunk_num)
            chunk_num += 1
            current_size = 0
            tf, tmp_path = _open_temp_tar(tar_dir)

    try:
        for input_dir in input_dirs:
            if not os.path.isdir(input_dir):
                continue
            for dirpath, dirnames, filenames in os.walk(input_dir):
                prune_excluded(dirpath, dirnames, excluded_real)

                for d in list(dirnames):
                    full_d = os.path.join(dirpath, d)
                    if os.path.islink(full_d):
                        dirnames.remove(d)
                        arcname = make_arcname(full_d, input_dir, no_prefix)
                        try:
                            tf.add(full_d, arcname=arcname, recursive=False)
                            any_added = True
                            current_size += 512
                            print("ADD", arcname)
                        except (OSError, tarfile.TarError):
                            pass

                for f in filenames:
                    if timeout_exceeded(timeout, start_time):
                        # the finally clause below flushes the chunk
                        return (False, any_added)
                    full_f = os.path.join(dirpath, f)
                    arcname = make_arcname(full_f, input_dir, no_prefix)
                    try:
                        if os.path.islink(full_f) or os.path.isfile(full_f):
                            file_size = os.path.getsize(full_f) if os.path.isfile(full_f) else 0
                            _split_if_needed(file_size)
                            tf.add(full_f, arcname=arcname)
                            any_added = True
                            current_size += file_size + 512
                            print("ADD", arcname)
                    except (OSError, tarfile.TarError):
                        pass
    finally:
        _flush_chunk(tf, tmp_path, current_size, tar_dir, chunk_num)

    return (True, any_added)


def _open_temp_tar(tar_dir):
    fd, tmp_path = tempfile.mkstemp(dir=tar_dir, prefix=TMP_PREFIX,
                                     suffix='.tar')
    os.close(fd)
    tf = tarfile.open(tmp_path, 'w', format=PAX_FORMAT)
    return tf, tmp_path


def _flush_chunk(tf, tmp_path, current_size, tar_dir, chunk_num):
    if tf is not None:
        tf.close()
    if current_size > 0:
        final_path = os.path.join(tar_dir, CHUNK_FMT.format(chunk_num))
        os.rename(tmp_path, final_path)
    else:
        try:
            os.unlink(tmp_path)
        except OSError:
            pass


def main(argv=None):
    """Verify tar chunks against disk and archive remaining files."""
    args = parse_args(argv)
    start_time = time.monotonic()

    tar_dir = os.path.abspath(args.tar_dir)
    trash_dir = os.path.abspath(args.trash)
    input_dirs = [os.path.abspath(d) for d in args.input]
    timeout = args.timeout

    for d in input_dirs:
        if not os.path.isdir(d):
            print(f'error: input directory does not exist: {d}', file=sys.stderr)
            sys.exit(1)

    input_real = set()
    for d in input_dirs:
        try:
            input_real.add(os.path.realpath(d))
        except OSError:
            pass

    for name, d in (('trash', trash_dir), ('tar', tar_dir)):
        try:
            real_d = os.path.realpath(d)
            for ir in input_real:
                if real_d == ir or real_d.startswith(ir + '/'):
                    print(f'warning: {name} directory {d} is inside input '
                          f'directory {ir}', file=sys.stderr)
                    break
        except OSError:
            pass

    if args.no_prefix:
        seen = {}
        for d in input_dirs:
            base = os.path.basename(d.rstrip('/'))
            if not base:
                print(f'error: --no-prefix cannot be used with input '
                      f'directory {d}', file=sys.stderr)
                sys.exit(1)
            if base in seen:
                print(f'error: --no-prefix requires unique input directory '
                      f'basenames: {seen[base]} and {d} are both {base!r}',
                      file=sys.stderr)
                sys.exit(1)
            seen[base] = d

    os.makedirs(trash_dir, exist_ok=True)

    salvage_tmp_chunks(tar_dir)

    ok1 = phase1_verify(tar_dir, trash_dir, input_dirs, timeout, start_time,
                        args.no_prefix)
    if not ok1:
        sys.exit(2)

    ok2, any_added = phase2_append(tar_dir, trash_dir, input_dirs, timeout,
                                    start_time, args.max_chunk_size,
                                    args.no_prefix)
    if not ok2:
        sys.exit(2)

    ok1 = phase1_verify(tar_dir, trash_dir, input_dirs, timeout, start_time,
                        args.no_prefix)
    if not ok1:
        sys.exit(2)

    if any_added:
        sys.exit(3)

    sys.exit(0)
