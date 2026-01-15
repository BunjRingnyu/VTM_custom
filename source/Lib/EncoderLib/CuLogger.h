#pragma once

#include <fstream>
#include <string>
#include "CommonLib/CodingStructure.h"
#include "CommonLib/UnitTools.h"   // for CU::getSplitAtDepth (depending on your VTM layout)

class CuLogger
{
public:
  std::ofstream fp;

  CuLogger()
  {
    fp.open("cu_partitions.csv");
    fp << "poc,x,y,w,h,splitSeries,cuDepth,splitPath\n";
  }

  ~CuLogger()
  {
    if (fp.is_open())
      fp.close();
  }

private:
  static const char* splitName(const PartSplit s)
  {
    switch (s)
    {
      case CU_QUAD_SPLIT: return "QT";
      case CU_HORZ_SPLIT: return "BT_H";
      case CU_VERT_SPLIT: return "BT_V";
      case CU_TRIH_SPLIT: return "TT_H";
      case CU_TRIV_SPLIT: return "TT_V";
      case CU_DONT_SPLIT: return "LEAF";
      default:            return "UNK";
    }
  }

  static std::string buildSplitPath(const CodingUnit& cu)
  {
    std::string path;
    for (unsigned d = 0; d < cu.depth; d++)
    {
      const PartSplit s = CU::getSplitAtDepth(cu, d);
      if (s == CU_DONT_SPLIT) break;

      if (!path.empty()) path += "->";
      path += splitName(s);
    }
    return path;
  }

public:
  void log(const CodingUnit& cu)
  {
    // only luma CUs (optional; you can remove if you want chroma too)
    if (!cu.Y().valid())
      return;

    const int x = cu.lumaPos().x;
    const int y = cu.lumaPos().y;
    const int w = cu.lumaSize().width;
    const int h = cu.lumaSize().height;

    const uint64_t series = (uint64_t)cu.splitSeries;
    const unsigned depth  = (unsigned)cu.depth;
    const std::string path = buildSplitPath(cu);

    fp << cu.slice->getPOC() << ","
       << x << "," << y << ","
       << w << "," << h << ","
       << series << ","
       << depth << ","
       << path
       << "\n";
  }
};
