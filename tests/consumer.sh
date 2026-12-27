#!/usr/bin/env bash
set -euo pipefail
build=$(cd "$1" && pwd)
prefix="$build/stage"
src="$build/consumer"
mkdir -p "$src"
cmake --install "$build" --prefix "$prefix"
cat >"$src/CMakeLists.txt" <<'END'
cmake_minimum_required(VERSION 3.20)
project(consume C CXX)
find_package(caracal 2 REQUIRED)
add_executable(consume main.c)
target_link_libraries(consume PRIVATE caracal::caracal)
add_executable(cpp main.cpp)
target_compile_features(cpp PRIVATE cxx_std_20)
target_compile_options(cpp PRIVATE -fno-exceptions)
target_link_libraries(cpp PRIVATE caracal::caracal)
END
cat >"$src/main.c" <<'END'
#include <caracal/caracal.h>
#include <stdio.h>
int main(void){
  puts(caracal_version_string());
  caracal_xr_config_t cfg;
  caracal_xr_detection_t hit;
  caracal_xr_config_init(&cfg);
  caracal_xr_detection_init(&hit);
  caracal_xr_print_init(&cfg.marker);
  static uint8_t gray[288*288], scratch[2u<<20];
  uint8_t id[16] = {42};
  cfg.camera.fx=cfg.camera.fy=600;
  cfg.camera.cx=cfg.camera.cy=143.5;
  int cells=0, count=0;
  size_t size=0, need=caracal_xr_workspace_size(288,288);
  caracal_workspace_t workspace={scratch, need};
  return caracal_abi_version()!=1 || !caracal_workspace_size(640,480) ||
         !need || need>sizeof(scratch) ||
         caracal_xr_encode_grid(&cfg.marker,id,NULL,0,&cells) || cells!=18 ||
         caracal_xr_render_svg(&cfg.marker,id,NULL,0,&size) || !size ||
         caracal_xr_render_gray(&cfg.marker,id,288,gray,288,sizeof(gray)) ||
         caracal_xr_detect(&cfg,workspace,gray,288,288,288,&hit,&count) ||
         count!=1 || hit.payload[0]!=42;
}
END
cat >"$src/main.cpp" <<'END'
#include <caracal/caracal.hpp>
int main(){caracal::detector d(640,480);return d.status();}
END
export LD_LIBRARY_PATH="$prefix/lib:$prefix/lib64:${LD_LIBRARY_PATH:-}"
export PKG_CONFIG_PATH="$(dirname "$(find "$prefix" -name caracal.pc -print -quit)")"
cmake -S "$src" -B "$src/build" -DCMAKE_PREFIX_PATH="$prefix"
cmake --build "$src/build" -j8
"$src/build/consume"
"$src/build/cpp"
cc -std=c99 -Wall -Wextra -Werror -pedantic "$src/main.c" $(pkg-config --cflags --libs caracal) -o "$src/plain"
"$src/plain"
"$prefix/bin/caracal_gen" --profile SC2 --id 195 --pixels 256 "$src/test.pgm"
"$prefix/bin/caracal_gen" --profile GRID --id 13 --circle .1 "$src/test.svg"
python3 -c 'import sys,xml.etree.ElementTree as ET; assert ET.parse(sys.argv[1]).getroot().attrib["width"]=="125.000000mm"' "$src/test.svg"
