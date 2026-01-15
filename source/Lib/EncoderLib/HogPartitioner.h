#pragma once

#include <cstdint>
#include <array>
#include <algorithm>
#include <cmath>

// IMPORTANT for VTM:
// Unit.h defines CompArea/UnitArea used by inline helpers inside Buffer.h
#include "CommonLib/Unit.h"
#include "CommonLib/Buffer.h"   // PelBuf, Pel, etc.

namespace vvenc
{

enum class HogSplit : uint8_t
{
  NO_SPLIT = 0,
  QT       = 1,
  BH       = 2,  // binary horizontal (top/bottom)
  BV       = 3,  // binary vertical   (left/right)
  TH       = 4,  // ternary horizontal (1/4–1/2–1/4 bands)
  TV       = 5   // ternary vertical   (1/4–1/2–1/4 bands)
};

struct HogInfo
{
  HogSplit split = HogSplit::NO_SPLIT;

  double energyE = 0.0;          // sum of gradient magnitudes over block
  double ratioR  = 0.0;          // directionality ratio

  std::array<double, 8> hist{};  // 8-bin HOG over whole block

  // Only meaningful if split is BH/BV/TH/TV
  double scoreBH = 0.0;
  double scoreBV = 0.0;
  double scoreTH = 0.0;
  double scoreTV = 0.0;
};

struct HogParams
{
  int    nbins      = 8;      // fixed 8
  double energyMin  = 5e3;    // low-energy floor -> NO_SPLIT
  double rOn        = 1.8;    // ratio threshold: QT vs MT
  double oriSlopDeg = 22.5;   // degrees around 0/180 and 90
  double eps        = 1e-9;
};

class HogPartitioner
{
public:
  explicit HogPartitioner(const HogParams& p = HogParams()) : m_p(p) {}

  // VTM PelBuf (AreaBuf<Pel>)
HogInfo decide(const CPelBuf& yBlk) const;

private:
  HogParams m_p;

  static inline int clampi(int v, int lo, int hi)
  {
    return (v < lo) ? lo : (v > hi) ? hi : v;
  }

  static inline double angdiff180(double a, double c)
  {
    double d = std::fabs(a - c);
    return std::min(d, 180.0 - d);
  }

  // Sobel -> mag/ori -> bilinear vote into 8-bin HOG
 void computeHogSobel(const CPelBuf& yBlk,
                     int x0, int y0, int w, int h,
                     std::array<double, 8>& H,
                     double& energyE) const;

  static double varAcrossRows(const double* rows, int nrows, int ncols);

double scoreBV(const CPelBuf& yBlk) const;
double scoreBH(const CPelBuf& yBlk) const;
double scoreTV(const CPelBuf& yBlk) const;
double scoreTH(const CPelBuf& yBlk) const;

  double computeRatioR(const std::array<double, 8>& H) const;
};

// Unit test function you can call from encmain.cpp or EncCu.cpp
void hog_unit_test();
//static void dumpBlockY32_csv(const CPelBuf& orgY, int poc, int x, int y);

} // namespace vvenc
