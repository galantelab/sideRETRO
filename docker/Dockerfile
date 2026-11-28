FROM ubuntu:26.04 AS builder

RUN set -e; \
    \
    apt update; \
    apt install -y \
      build-essential \
      git \
      meson \
      ninja-build \
      python3 \
      python3-setuptools \
      python3-wheel

COPY . /sider

WORKDIR /sider

RUN set -e; \
    \
    meson setup \
      --buildtype=release \
      --default-library=static \
      --wrap-mode=forcefallback \
      private_build; \
    meson compile -C private_build

FROM ubuntu:26.04

LABEL maintainer="tmiller@mochsl.org.br"

RUN set -e; \
    \
    apt update; \
    apt install -y --no-install-recommends ca-certificates; \
    rm -rf /var/lib/apt/lists/*

COPY --from=builder /sider/private_build/src/sider /usr/local/bin/

ENTRYPOINT ["sider"]
