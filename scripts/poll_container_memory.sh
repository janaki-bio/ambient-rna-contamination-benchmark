#!/usr/bin/env bash
# Log a running container's cgroup memory once per second until it exits.
# Usage: scripts/poll_container_memory.sh <container-name> <log-file>
# Columns (bytes): time current peak anon file
#   current/peak: cgroup memory.current / memory.peak (include file cache)
#   anon: R's own memory (heap), what the OOM killer counts against the cap
#   file: page cache from reading data files (reclaimable)
set -uo pipefail

NAME="$1"
LOG="$2"

# Wait up to 60 s for the container to start.
for _ in $(seq 60); do
  docker ps --format '{{.Names}}' | grep -qx "$NAME" && break
  sleep 1
done

echo "time current peak anon file" > "$LOG"
while docker ps --format '{{.Names}}' | grep -qx "$NAME"; do
  v=$(docker exec "$NAME" sh -c \
    'cat /sys/fs/cgroup/memory.current /sys/fs/cgroup/memory.peak;
     grep -E "^(anon|file) " /sys/fs/cgroup/memory.stat | cut -d" " -f2' \
    2>/dev/null | tr '\n' ' ')
  [[ -n "$v" ]] && echo "$(date -u +%H:%M:%S) $v" >> "$LOG"
  sleep 1
done
