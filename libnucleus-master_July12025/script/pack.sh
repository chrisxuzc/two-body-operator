#!/bin/bash

tar -zcvf libnucleus.tar.gz \
    --exclude=.git \
    --exclude=.vscode \
    --exclude=.cache \
    --exclude=build \
    --exclude=linux_build \
    --exclude=data \
    --exclude=result \
    --exclude=log \
    --exclude=output \
    --exclude=temp \
    --exclude=work \
    --exclude=libnucleus.tar.gz \
    ${PWD}/