#!/usr/bin/env python3
"""Ask a running ``embed_server.py`` to embed one FASTA file.

Usage: ``embed_client.py SOCKET IN.fasta OUT.semb`` (or ``SOCKET quit``).
Only the standard library is imported, so the client starts in milliseconds.
"""

import socket
import sys
from pathlib import Path


def main() -> int:
    """Send one request and return 0 when the server answers ``ok``."""
    if len(sys.argv) == 3 and sys.argv[2] == "quit":
        request = "quit"
    elif len(sys.argv) == 4:
        request = f"{Path(sys.argv[2]).resolve()}\t{Path(sys.argv[3]).resolve()}"
        # A request is one line with one tab between the two paths.
        if request.count("\t") != 1 or "\n" in request or "\r" in request:
            sys.stderr.write("paths must not contain a tab or a line break\n")
            return 2
    else:
        sys.stderr.write(__doc__)
        return 2
    with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as client:
        client.connect(sys.argv[1])
        client.sendall((request + "\n").encode())
        reply = client.makefile(encoding="utf-8").readline().strip()
    if reply != "ok":
        sys.stderr.write(f"embed server: {reply}\n")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
