#pragma message(">>> Compiling HogPartitioner.cpp <<<")

#include "HogPartitioner.h"
#include <cstdio>
#include <cmath>

namespace vvenc
{
static constexpr double PI_D = 3.1415926535897932384626433832795;

// -----------------------------------------------------------------------------
// Sobel + HOG
// -----------------------------------------------------------------------------
void HogPartitioner::computeHogSobel(
    const CPelBuf& yBlk,
    int x0, int y0, int w, int h,
    std::array<double, 8>& H,
    double& energyE) const
{
  H.fill(0.0);
  energyE = 0.0;

  const int W  = yBlk.width;
  const int Hh = yBlk.height;

  const double binW = 180.0 / 8.0;

  for (int yy = 0; yy < h; ++yy)
  {
    const int y = y0 + yy;

    for (int xx = 0; xx < w; ++xx)
    {
      const int x = x0 + xx;

      auto pelAt = [&](int xi, int yi) -> int
      {
        xi = clampi(xi, 0, W  - 1);
        yi = clampi(yi, 0, Hh - 1);
        return (int)yBlk.at(xi, yi); // AreaBuf::at(x,y)
      };

      const int xm1 = x - 1, xp1 = x + 1;
      const int ym1 = y - 1, yp1 = y + 1;

      // 3x3 neighborhood (replicate borders via clamp)
      const int p00 = pelAt(xm1, ym1);
      const int p01 = pelAt(x,   ym1);
      const int p02 = pelAt(xp1, ym1);

      const int p10 = pelAt(xm1, y);
      const int p12 = pelAt(xp1, y);

      const int p20 = pelAt(xm1, yp1);
      const int p21 = pelAt(x,   yp1);
      const int p22 = pelAt(xp1, yp1);

      // Sobel
      const int gx = (-p00 + p02) + (-2*p10 + 2*p12) + (-p20 + p22);
      const int gy = (-p00 - 2*p01 - p02) + (p20 + 2*p21 + p22);

      const double mag = std::hypot((double)gx, (double)gy);
      energyE += mag;

      // orientation in [0,180)
      double ori = std::atan2((double)gy, (double)gx) * (180.0 / PI_D);
      if (ori < 0.0)    ori += 180.0;
      if (ori >= 180.0) ori -= 180.0;

      // bilinear binning into 8 bins over [0,180)
      const double f  = ori / binW;                // [0..8)
      const double ff = std::floor(f);
      const int    b0 = ((int)ff) & 7;            // 0..7
      const int    b1 = (b0 + 1) & 7;
      const double w1 = f - ff;
      const double w0 = 1.0 - w1;

      H[b0] += w0 * mag;
      H[b1] += w1 * mag;
    }
  }
}

// rows: row-major [nrows x ncols], returns sum over cols of var(rows(:,col))
double HogPartitioner::varAcrossRows(const double* rows, int nrows, int ncols)
{
  double sumVar = 0.0;
  for (int c = 0; c < ncols; ++c)
  {
    double mean  = 0.0;
    double mean2 = 0.0;
    for (int r = 0; r < nrows; ++r)
    {
      const double v = rows[r*ncols + c];
      mean  += v;
      mean2 += v*v;
    }
    mean  /= (double)nrows;
    mean2 /= (double)nrows;
    sumVar += std::max(0.0, mean2 - mean*mean);
  }
  return sumVar;
}

double HogPartitioner::computeRatioR(const std::array<double, 8>& H) const
{
  // 8 bin centers: (i+0.5)*22.5 => 11.25..168.75
  const double binW = 180.0 / 8.0;

  double Hhor = 0.0;
  double Hver = 0.0;

  for (int i = 0; i < 8; ++i)
  {
    const double ctr = (i + 0.5) * binW;

    const bool isVer = (angdiff180(ctr,   0.0) <= m_p.oriSlopDeg) ||
                       (angdiff180(ctr, 180.0) <= m_p.oriSlopDeg);
    const bool isHor = (angdiff180(ctr,  90.0) <= m_p.oriSlopDeg);

    if (isVer) Hver += H[i];
    if (isHor) Hhor += H[i];
  }

  const double a = std::max(Hhor, Hver);
  const double b = std::max(m_p.eps, std::min(Hhor, Hver));
  return a / b;
}

// -----------------------------------------------------------------------------
// Scores (variance of region-HOGs)
// -----------------------------------------------------------------------------
double HogPartitioner::scoreBV(const CPelBuf& yBlk) const
{
  const int w  = yBlk.width;
  const int h  = yBlk.height;
  const int w2 = w / 2;

  std::array<double,8> HL, HR;
  double EL=0.0, ER=0.0;

  computeHogSobel(yBlk, 0,  0, w2,     h, HL, EL);
  computeHogSobel(yBlk, w2, 0, w - w2, h, HR, ER);

  double rows[2*8];
  for (int i=0;i<8;i++){ rows[0*8+i]=HL[i]; rows[1*8+i]=HR[i]; }
  return varAcrossRows(rows, 2, 8);
}

double HogPartitioner::scoreBH(const CPelBuf& yBlk) const
{
  const int w  = yBlk.width;
  const int h  = yBlk.height;
  const int h2 = h / 2;

  std::array<double,8> HT, HB;
  double ET=0.0, EB=0.0;

  computeHogSobel(yBlk, 0, 0,  w, h2,     HT, ET);
  computeHogSobel(yBlk, 0, h2, w, h - h2, HB, EB);

  double rows[2*8];
  for (int i=0;i<8;i++){ rows[0*8+i]=HT[i]; rows[1*8+i]=HB[i]; }
  return varAcrossRows(rows, 2, 8);
}

double HogPartitioner::scoreTV(const CPelBuf& yBlk) const
{
  const int w = yBlk.width;
  const int h = yBlk.height;

  // 1/4, 1/2, 1/4 (8/16/8 when w=32)
  const int wq = w / 4;
  const int wm = w / 2;
  const int wr = w - (wq + wm);

  std::array<double,8> H0, H1, H2;
  double E0=0.0, E1=0.0, E2=0.0;

  computeHogSobel(yBlk, 0,      0, wq, h, H0, E0);
  computeHogSobel(yBlk, wq,     0, wm, h, H1, E1);
  computeHogSobel(yBlk, wq+wm,  0, wr, h, H2, E2);

  double rows[3*8];
  for (int i=0;i<8;i++){ rows[0*8+i]=H0[i]; rows[1*8+i]=H1[i]; rows[2*8+i]=H2[i]; }
  return varAcrossRows(rows, 3, 8);
}

double HogPartitioner::scoreTH(const CPelBuf& yBlk) const
{
  const int w = yBlk.width;
  const int h = yBlk.height;

  // 1/4, 1/2, 1/4 (8/16/8 when h=32)
  const int hq = h / 4;
  const int hm = h / 2;
  const int hb = h - (hq + hm);

  std::array<double,8> H0, H1, H2;
  double E0=0.0, E1=0.0, E2=0.0;

  computeHogSobel(yBlk, 0, 0,      w, hq, H0, E0);
  computeHogSobel(yBlk, 0, hq,     w, hm, H1, E1);
  computeHogSobel(yBlk, 0, hq+hm,  w, hb, H2, E2);

  double rows[3*8];
  for (int i=0;i<8;i++){ rows[0*8+i]=H0[i]; rows[1*8+i]=H1[i]; rows[2*8+i]=H2[i]; }
  return varAcrossRows(rows, 3, 8);
}

// -----------------------------------------------------------------------------
// Decision
// -----------------------------------------------------------------------------
HogInfo HogPartitioner::decide(const CPelBuf& yBlk) const
{
  HogInfo out{};

  // STAMP: prove we are executing this exact TU
  // (keep these until you're done hunting duplicates)
  // std::printf("[HOG DECIDE] %s:%d\n", __FILE__, __LINE__);

  // Whole-block HOG + energy
  double E = 0.0;
  computeHogSobel(yBlk, 0, 0, yBlk.width, yBlk.height, out.hist, E);
  out.energyE = E;

  // Early out
  if (E < m_p.energyMin)
  {
    out.split  = HogSplit::NO_SPLIT;
    out.ratioR = 0.0;
    return out;
  }

  out.ratioR = computeRatioR(out.hist);

  // Balanced / isotropic -> QT
  if (out.ratioR < m_p.rOn)
  {
    out.split = HogSplit::QT;
    return out;
  }

  // Directional -> choose best MT split by variance-of-region-HOGs
  out.scoreBH = scoreBH(yBlk);
  out.scoreBV = scoreBV(yBlk);
  out.scoreTH = scoreTH(yBlk);
  out.scoreTV = scoreTV(yBlk);

  double best = out.scoreBH;
  HogSplit bestSplit = HogSplit::BH;

  if (out.scoreBV > best) { best = out.scoreBV; bestSplit = HogSplit::BV; }
  if (out.scoreTH > best) { best = out.scoreTH; bestSplit = HogSplit::TH; }
  if (out.scoreTV > best) { best = out.scoreTV; bestSplit = HogSplit::TV; }

  out.split = bestSplit;
  return out;
}

// ============================================================================
// Unit test
//  - Prints a TU stamp, and prints scores by calling decide() and then printing
//    r.scoreXX (so you don't depend on internal prints)
// ============================================================================
void hog_unit_test()
{
  std::printf("[HOG UNIT TEST] %s:%d\n", __FILE__, __LINE__);

  const int W = 32, H = 32;
  static Pel buf[W * H];

  // VTM PelBuf (AreaBuf<Pel>) ctor: (ptr, stride, width, height)
  PelBuf pb(buf, W, W, H);

  HogPartitioner hog;

  auto run = [&](const char* name)
  {
    HogInfo r = hog.decide(pb);
    //std::printf("[HOG TEST] %s -> split=%d E=%.1f R=%.2f\n",
    //            name, (int)r.split, r.energyE, r.ratioR);

    // Always show scores (even if split ended up QT / NO_SPLIT they will be 0)
    //std::printf("[HOG SCORES] BH=%.6e BV=%.6e TH=%.6e TV=%.6e\n",
    //            r.scoreBH, r.scoreBV, r.scoreTH, r.scoreTV);
  };

  // Vertical edge
  for (int y=0;y<H;y++) for (int x=0;x<W;x++) buf[y*W+x] = (x < 16) ? 0 : 255;
  run("Vertical edge");

  // Horizontal edge
  for (int y=0;y<H;y++) for (int x=0;x<W;x++) buf[y*W+x] = (y < 16) ? 0 : 255;
  run("Horizontal edge");

  // Flat
  for (int i=0;i<W*H;i++) buf[i] = 128;
  run("Flat");
}



} // namespace vvenc
