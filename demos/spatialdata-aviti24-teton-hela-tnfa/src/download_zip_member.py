# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Download a single member of a remote zip file, using HTTP range requests.

The Zenodo record for this demo is one 10 GB zip, mostly bulk RNA-seq FASTQ files.
Only the AVITI24 (Teton) RawCellStats parquet file (~520 MB compressed) is needed here,
so we read the zip's central directory and then stream only that member's bytes.
"""
import argparse
import io
import os
import shutil
import time
import urllib.request
import zipfile


class HttpRangeFile(io.RawIOBase):
    """A read-only, seekable file object backed by HTTP range requests."""

    def __init__(self, url, retries=10):
        self.retries = retries
        response = self._open(urllib.request.Request(url, method="HEAD"))
        self.url = response.url  # Resolve redirects once.
        self.size = int(response.headers["Content-Length"])
        self.pos = 0

    def _open(self, request):
        for attempt in range(self.retries):
            try:
                return urllib.request.urlopen(request, timeout=120)
            except OSError:
                if attempt == self.retries - 1:
                    raise
                time.sleep(3)

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=io.SEEK_SET):
        if whence == io.SEEK_SET:
            self.pos = offset
        elif whence == io.SEEK_CUR:
            self.pos += offset
        else:
            self.pos = self.size + offset
        return self.pos

    def read(self, n=-1):
        if n is None or n < 0:
            n = self.size - self.pos
        n = min(n, self.size - self.pos)
        if n <= 0:
            return b""
        headers = {"Range": f"bytes={self.pos}-{self.pos + n - 1}"}
        data = self._open(urllib.request.Request(self.url, headers=headers)).read()
        self.pos += len(data)
        return data

    def readinto(self, b):
        data = self.read(len(b))
        b[:len(data)] = data
        return len(data)


def download_member(url, member, output_path):
    # Buffer reads in 16 MB blocks, so the member's data is streamed with few requests.
    remote = io.BufferedReader(HttpRangeFile(url), buffer_size=1 << 24)
    with zipfile.ZipFile(remote) as zf:
        info = zf.getinfo(member)
        print(f"Downloading {member} ({info.compress_size:,} bytes compressed, {info.file_size:,} bytes)")
        tmp_path = f"{output_path}.tmp"
        with zf.open(info) as src, open(tmp_path, "wb") as dst:
            # ZipExtFile checks the CRC-32 of the member when it reaches the end.
            shutil.copyfileobj(src, dst, length=1 << 24)
    os.replace(tmp_path, output_path)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('-u', '--url', type=str, required=True, help='URL of the remote zip file')
    parser.add_argument('-m', '--member', type=str, required=True, help='Path of the member within the zip file')
    parser.add_argument('-o', '--output', type=str, required=True, help='Output file')
    args = parser.parse_args()
    download_member(args.url, args.member, args.output)
