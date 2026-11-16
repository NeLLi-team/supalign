#!/usr/bin/env python3
r"""Keep the teacher model loaded and embed FASTA files on request.

Loading the 650M-parameter model takes several seconds, far longer than
embedding a typical family. This server loads it once and then answers
requests on a Unix socket. A request is one line, ``<in.fasta>\t<out.semb>``;
the reply is ``ok`` or ``error <message>``. ``embed_client.py`` sends one
request. Stop the server with the request ``quit``.
"""

import argparse
import logging
import socket
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from export_emb import embed_family, read_sequences, write_family
from head import Head
from plm import ResidueEncoder

logger = logging.getLogger("embed_server")


def main() -> int:
    """Load the model, then serve requests until ``quit``."""
    logging.basicConfig(level=logging.INFO, format="%(message)s", stream=sys.stderr)
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument(
        "--head", type=Path, required=True, help="teacher head directory"
    )
    parser.add_argument("--socket", type=Path, required=True)
    parser.add_argument("--device", default="cuda")
    args = parser.parse_args()
    encoder = ResidueEncoder(device=args.device)
    head = Head.load(args.head, device=args.device)
    args.socket.unlink(missing_ok=True)
    with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as server:
        server.bind(str(args.socket))
        server.listen(16)
        logger.info("ready on %s", args.socket)
        stop = False
        while not stop:
            connection, _ = server.accept()
            # A client that went away (for example killed at a time limit)
            # must not stop the server: its reply fails, the next one works.
            try:
                with connection, connection.makefile("rw", encoding="utf-8") as stream:
                    request = stream.readline().rstrip("\n")
                    stop = request == "quit"
                    stream.write("ok\n" if stop else answer(request, encoder, head))
            except OSError:
                logger.exception("connection failed")
    args.socket.unlink(missing_ok=True)
    return 0


def answer(request: str, encoder: ResidueEncoder, head: Head) -> str:
    """Embed the FASTA file of one request and return the reply line."""
    try:
        fasta, out = request.split("\t")
        vectors = embed_family(encoder, head, read_sequences(Path(fasta)))
        write_family(Path(out), vectors, head.scale().item(), head.null.item())
    except (OSError, ValueError, RuntimeError) as err:
        logger.exception("request failed: %r", request)
        return f"error {err}\n"
    return "ok\n"


if __name__ == "__main__":
    raise SystemExit(main())
