#pragma once
#include <caracal/caracal.h>
struct gray_view {
  caracal_image_t value;
  gray_view(const uint8_t *p, int w, int h, int stride)
    : value{CARACAL_PIXFMT_GRAY8,w,h,0,p,size_t(stride),nullptr,0,nullptr,0} {}
  operator const caracal_image_t *() const { return &value; }
};
