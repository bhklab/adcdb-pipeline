#!/usr/bin/env bash
set -euo pipefail

tables=$1
archive=$2
mkdir -p "$(dirname "$archive")"
temporary_archive=$(mktemp "${archive}.XXXXXX")
trap 'rm -f "$temporary_archive"' EXIT
COPYFILE_DISABLE=1 tar --exclude=.snakemake_timestamp \
  -C "$(dirname "$tables")" -cf - "$(basename "$tables")" | gzip -9 >"$temporary_archive"
chmod 644 "$temporary_archive"
mv -f "$temporary_archive" "$archive"
