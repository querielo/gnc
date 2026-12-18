FROM debian:bookworm-slim AS builder

RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake pkg-config libzstd-dev zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /src
COPY CMakeLists.txt ./
COPY include/ include/
COPY completions/ completions/
COPY src/ src/
COPY packaging/gnc.pc.in packaging/gnc.pc.in

RUN cmake -S . -B build -DGNC_NATIVE_OPT=OFF -DCMAKE_INSTALL_PREFIX=/usr/local -DCMAKE_BUILD_TYPE=Release \
    && cmake --build build -j \
    && cmake --install build

FROM debian:bookworm-slim

RUN apt-get update && apt-get install -y --no-install-recommends \
        libzstd1 zlib1g \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /usr/local/bin/gnc /usr/local/bin/gnc
COPY --from=builder /usr/local/lib/libgnc* /usr/local/lib/
COPY --from=builder /usr/local/include/gnc.h /usr/local/include/gnc.h
RUN ldconfig

LABEL org.opencontainers.image.title="GNC" \
      org.opencontainers.image.description="Lossless Pan-Genome Archives for Zero-Decode Analytics" \
      org.opencontainers.image.version="1.0.0" \
      org.opencontainers.image.licenses="MIT"

ENTRYPOINT ["gnc"]
CMD ["--help"]
