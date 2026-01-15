// ============================================================================
// TsLogger.h
// Logs ONLY luma (Y) transform-skip flag decisions (ts_flag)
// Output: tu_ts_flag.csv
// Columns: poc, tu_x, tu_y, tu_w, tu_h, tsFlag
// ============================================================================

#pragma once

#include <fstream>
#include "CommonLib/Unit.h"

class TsLogger
{
public:
  std::ofstream fp;

  TsLogger()
  {
    fp.open("tu_ts_flag.csv");
    fp << "poc,tu_x,tu_y,tu_w,tu_h,tsFlag\n";
  }

  ~TsLogger()
  {
    if (fp.is_open())
      fp.close();
  }

  void log(const TransformUnit& tu, ComponentID compID, int tsFlag)
  {
    // Y only
    if (compID != COMPONENT_Y) return;
    if (!tu.cu || !tu.cu->slice) return;

    const CompArea& blk = tu.blocks[compID];
    if (!blk.valid()) return;

    fp << tu.cu->slice->getPOC() << ","
       << blk.pos().x << "," << blk.pos().y << ","
       << blk.size().width << "," << blk.size().height << ","
       << tsFlag
       << "\n";
  }
};
