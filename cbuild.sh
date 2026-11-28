#!/bin/bash
## Configure and compile the project
##   ./cbuild.sh            -> Debug   (default, see config/fortranFlag.cmake)
##   ./cbuild.sh Release    -> Release (-O2)

BUILD_TYPE=${1:-Debug}

cmake -S. -Bbuild -DCMAKE_BUILD_TYPE=${BUILD_TYPE}
cmake --build build
