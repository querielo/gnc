#!/usr/bin/env bash
set -euo pipefail
image=${1:?supply an image name}
docker build -t "$image" .
docker run --rm --entrypoint sh "$image" -ec '
    cd /tmp
    printf ">one\nacGTNN\n" > demo.fa
    gnc pack demo.fa demo.gnc
    gnc verify demo.gnc
    gnc twobit --zero-decode demo.gnc demo.2bit
    gnc faidx --twobit demo.2bit one:2-5 | grep -Fx CGTN
    gnc unpack demo.gnc restored
    test "$(sha256sum < demo.fa)" = "$(sha256sum < restored/demo.fa)"
'
