// ============================================================================
// TuLogger.h (UPDATED for your VTM branch)
// - Logs ONLY luma (Y) TUs
// - Transform-skip is NOT available in TransformUnit/CodingUnit in your branch
//   (it is logged separately from CABACWriter::ts_flag via TsLogger)
// - Writes: poc, CU geom, TU geom, tuDepth, cbfY, noResidual, mtsIdxY
// ============================================================================

#pragma once

#include <fstream>

#include "CommonLib/CodingStructure.h"
#include "CommonLib/Unit.h"

class TuLogger
{
public:
  std::ofstream fp;

  TuLogger()
  {
    fp.open("tu_partitions.csv");
    fp << "poc,"
          "cu_x,cu_y,cu_w,cu_h,"
          "tu_x,tu_y,tu_w,tu_h,"
          "tuDepth,cbfY,noResidual,mtsIdxY\n";
  }

  ~TuLogger()
  {
    if (fp.is_open())
      fp.close();
  }

  void log(const TransformUnit& tu)
  {
    const CodingUnit* cu = tu.cu;
    if (!cu || !cu->slice) return;

    // ---- ONLY LUMA (Y) ----
    const CompArea& blkY = tu.blocks[COMPONENT_Y];
    if (!blkY.valid()) return;

    const int poc = cu->slice->getPOC();

    // CU luma geometry
    const int cu_x = cu->lumaPos().x;
    const int cu_y = cu->lumaPos().y;
    const int cu_w = cu->lumaSize().width;
    const int cu_h = cu->lumaSize().height;

    // TU luma geometry
    const int tu_x = blkY.pos().x;
    const int tu_y = blkY.pos().y;
    const int tu_w = blkY.size().width;
    const int tu_h = blkY.size().height;

    const int tuDepth   = (int)tu.depth;
    const int cbfY      = tu.cbf[COMPONENT_Y] ? 1 : 0;
    const int noRes     = tu.noResidual ? 1 : 0;
    const int mtsIdxY   = (int)tu.mtsIdx[COMPONENT_Y];

    fp << poc << ","
       << cu_x << "," << cu_y << "," << cu_w << "," << cu_h << ","
       << tu_x << "," << tu_y << "," << tu_w << "," << tu_h << ","
       << tuDepth << ","
       << cbfY << ","
       << noRes << ","
       << mtsIdxY
       << "\n";
  }
};
