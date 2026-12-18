#include "image.h"
#include <cstdlib>

namespace surf {

void Image::allocPixels(int w, int h) {
  _width = w;
  _height = h;
  _orihi = h;
  _ref = false;
  if (w <= 0 || h <= 0) {
    _buf = NULL;
    _pixels = NULL;
    return;
  }
  _buf = new double[static_cast<size_t>(w) * static_cast<size_t>(h)]();
  _pixels = new double*[h];
  for (int y = 0; y < h; ++y) {
    _pixels[y] = _buf + static_cast<size_t>(y) * static_cast<size_t>(w);
  }
}

Image::Image(const int w, const int h) {
  allocPixels(w, h);
}

Image::Image(double **pixels, int w, int h) {
  _width = w;
  _height = h;
  _orihi = h;
  _buf = NULL;
  _pixels = pixels;
  _ref = true;
}

Image::~Image() {
  if (!_ref) {
    delete[] _pixels;
    delete[] _buf;
  }
  _pixels = NULL;
  _buf = NULL;
}

double **Image::getPixels() const {
  return _pixels;
}

int Image::getWidth() {
  return _width;
}

int Image::getHeight() {
  return _height;
}

void Image::setWidth(int wi) {
  _width = wi;
}

void Image::setHeight(int hi) {
  _height = hi;
}

}
