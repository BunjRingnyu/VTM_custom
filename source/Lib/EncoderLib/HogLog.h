#pragma once
#include <cstdio>
#include <cstdint>

namespace vvenc
{

// Simple append-only CSV logger.
// One file per run, easy to compare with MATLAB.
struct HogSplitLogger
{
  static void append(
      int poc,
      int x, int y,
      int w, int h,
      int split,          // (int)HogSplit
      double E,
      double R,
      double sBH,
      double sBV,
      double sTH,
      double sTV)
  {
    // NOTE: path relative to working dir
    const char* fname = "hog_logs/hog_splits.csv";
    FILE* f = std::fopen(fname, "a");
    if (!f) return;

    // If file is empty, write header.
    // (Cheap check: ftell after seek to end)
    std::fseek(f, 0, SEEK_END);
    long sz = std::ftell(f);
    if (sz == 0)
    {
      std::fprintf(f, "poc,x,y,w,h,split,E,R,scoreBH,scoreBV,scoreTH,scoreTV\n");
    }

    std::fprintf(f,
      "%d,%d,%d,%d,%d,%d,%.10f,%.10f,%.10e,%.10e,%.10e,%.10e\n",
      poc, x, y, w, h, split, E, R, sBH, sBV, sTH, sTV);

    std::fclose(f);
  }
};

} // namespace vvenc
