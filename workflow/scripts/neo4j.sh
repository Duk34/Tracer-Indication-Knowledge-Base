#!/usr/bin/env bash
# Local Neo4j for the knowledge graph (Docker, localhost only, no password).
#   neo4j.sh start      start Neo4j 5 (creates the container on first use)
#   neo4j.sh load DIR   build the graph from DIR/{tracers,targets,indications}.csv
#   neo4j.sh queries    run the example queries in workflow/cypher/queries.cypher
#   neo4j.sh stop       remove the container (the graph is gone; start + load rebuild it)
# Messages go to stderr; `load` prints the node and relationship counts to stdout.
set -euo pipefail

CYPHER_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../cypher" && pwd)"
NAME="tikb-kg"
IMAGE="neo4j:5"   # tested with 5.26

cypher() { docker exec -i "$NAME" cypher-shell --format plain "$@"; }

case "${1:-}" in
  start)
    if ! docker ps -a --format '{{.Names}}' | grep -qx "$NAME"; then
      docker run -d --name "$NAME" \
        -p 127.0.0.1:7474:7474 -p 127.0.0.1:7687:7687 \
        -e NEO4J_AUTH=none \
        "$IMAGE" > /dev/null
    else
      docker start "$NAME" > /dev/null
    fi
    printf 'waiting for Neo4j' >&2
    until cypher "RETURN 1" > /dev/null 2>&1; do
      if [ "$(docker inspect -f '{{.State.Running}}' "$NAME")" != "true" ]; then
        echo " container stopped, see: docker logs $NAME" >&2; exit 1
      fi
      printf '.' >&2; sleep 2
    done
    echo " ready: http://localhost:7474 (connect without authentication)" >&2
    ;;
  load)
    dir="${2:?usage: neo4j.sh load DIR}"
    # Copy instead of bind-mounting: the Neo4j entrypoint chowns mounted folders,
    # which fails on /mnt/c (Windows filesystem).
    for name in tracers targets indications; do
      docker cp "$dir/$name.csv" "$NAME:/var/lib/neo4j/import/$name.csv" > /dev/null
    done
    cypher < "$CYPHER_DIR/load.cypher"
    ;;
  queries) cypher < "$CYPHER_DIR/queries.cypher" ;;
  stop)    docker rm -f "$NAME" > /dev/null && echo "stopped" >&2 ;;
  *)       sed -n '2,7p' "$0" >&2; exit 1 ;;
esac
