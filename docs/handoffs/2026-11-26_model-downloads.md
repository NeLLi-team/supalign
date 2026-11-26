# Public model downloads

**Date:** 2026-11-26 UTC

**Branch:** main

**HEAD:** 02e7b0b before the download change

## Context & Status

The owner opened the v0.1.1 model downloads to everyone at the existing URL.
The earlier private alpha instructions describe the November 16 deployment.

## Technical Implementation

### Work Completed

Removed the Caddy login and the downloader's password prompt. Updated the
origin unit and rebuilt the public download page. The downloader still
resumes partial files and checks their SHA-256 digests.

### Outcomes

All six public paths returned HTTP 200 on the origin and over HTTPS. A
complete CPU teacher transfer matched the published checksum. The GPU head
passed verification after a fresh download and after a resumed transfer.

## Key Decisions

The existing tunnel serves the model download directory. The application
source remains in the private GitHub repository.

## Moving Forward

### Next Steps

Users with an older checkout can pull `main` for the updated download script.

### Blockers

None for anonymous model downloads.
