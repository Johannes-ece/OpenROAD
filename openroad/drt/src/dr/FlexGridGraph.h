// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2019-2025, The OpenROAD Authors

#pragma once

#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "boost/container/flat_map.hpp"
#include "boost/container/flat_set.hpp"
#include "db/drObj/drPin.h"
#include "db/infra/frBox.h"
#include "db/obj/frTrackPattern.h"
#include "db/tech/frConstraint.h"
#include "db/tech/frLayer.h"
#include "db/tech/frTechObject.h"
#include "dr/FlexMazeTypes.h"
#include "dr/FlexWavefront.h"
#include "dr/WatermarkCost.h"
#include "drt-global.h"
#include "frBaseTypes.h"
#include "frDesign.h"
#include "odb/dbTypes.h"
#include "utl/Logger.h"

#include <bitset>
#include <queue>
namespace drt::upstream {
class FlexWavefrontGrid
{
 public:
  FlexWavefrontGrid(int xIn,
                    int yIn,
                    int zIn,
                    frCoord vLengthXIn,
                    frCoord vLengthYIn,
                    bool prevViaUpIn,
                    frCoord tLengthIn,
                    frCoord distIn,
                    frCost pathCostIn,
                    frCost costIn,
                    const std::bitset<WAVEFRONTBITSIZE>& backTraceBufferIn = {})
      : xIdx_(xIn),
        yIdx_(yIn),
        zIdx_(zIn),
        pathCost_(pathCostIn),
        cost_(costIn),
        vLengthX_(vLengthXIn),
        vLengthY_(vLengthYIn),
        dist_(distIn),
        prevViaUp_(prevViaUpIn),
        tLength_(tLengthIn),
        backTraceBuffer_(backTraceBufferIn)
  {
  }
  bool operator<(const FlexWavefrontGrid& b) const
  {
    if (cost_ != b.cost_) {
      return cost_ > b.cost_;  // prefer smaller cost
    }
    if (dist_ != b.dist_) {
      return dist_ > b.dist_;  // prefer routing close to pin gravity center
                               // (centerPt)
    }
    if (zIdx_ != b.zIdx_) {
      return zIdx_ < b.zIdx_;  // prefer upper layer
    }
    if (pathCost_ != b.pathCost_) {
      return pathCost_ < b.pathCost_;  // prefer larger pathcost, DFS-style
    }
    if (xIdx_ != b.xIdx_) {
      return xIdx_ > b.xIdx_;  // prefer smaller x for stable tie-breaking
    }
    if (yIdx_ != b.yIdx_) {
      return yIdx_ > b.yIdx_;  // prefer smaller y for stable tie-breaking
    }
    if (getLastDir() != b.getLastDir()) {
      return getLastDir() > b.getLastDir();
    }
    if (prevViaUp_ != b.prevViaUp_) {
      return prevViaUp_ > b.prevViaUp_;
    }
    if (tLength_ != b.tLength_) {
      return tLength_ > b.tLength_;
    }
    if (vLengthX_ != b.vLengthX_) {
      return vLengthX_ > b.vLengthX_;
    }
    if (vLengthY_ != b.vLengthY_) {
      return vLengthY_ > b.vLengthY_;
    }
    return backTraceBuffer_.to_ulong() > b.backTraceBuffer_.to_ulong();
  }
  // getters
  frMIdx x() const { return xIdx_; }
  frMIdx y() const { return yIdx_; }
  frMIdx z() const { return zIdx_; }
  frCost getPathCost() const { return pathCost_; }
  frCost getCost() const { return cost_; }
  const std::bitset<WAVEFRONTBITSIZE>& getBackTraceBuffer() const
  {
    return backTraceBuffer_;
  }
  frCoord getLength() const { return vLengthX_; }
  void getVLength(frCoord& vLengthXIn, frCoord& vLengthYIn) const
  {
    vLengthXIn = vLengthX_;
    vLengthYIn = vLengthY_;
  }
  bool isPrevViaUp() const { return prevViaUp_; }
  frCoord getTLength() const { return tLength_; }
  frUInt4 getId() const { return id_; }
  frUInt4 getParentId() const { return parent_id_; }
  // setters

  void resetLength()
  {
    vLengthX_ = 0;
    vLengthY_ = 0;
  }
  void setPrevViaUp(bool in) { prevViaUp_ = in; }
  frDirEnum getLastDir() const
  {
    auto currDirVal = backTraceBuffer_.to_ulong() & 0b111u;
    return static_cast<frDirEnum>(currDirVal);
  }
  bool isBufferFull() const
  {
    std::bitset<WAVEFRONTBITSIZE> mask = WAVEFRONTBUFFERHIGHMASK;
    return (mask & backTraceBuffer_).any();
  }
  frDirEnum shiftAddBuffer(const frDirEnum& dir)
  {
    auto retBS = static_cast<frDirEnum>(
        (backTraceBuffer_ >> (WAVEFRONTBITSIZE - DIRBITSIZE)).to_ulong());
    backTraceBuffer_ <<= DIRBITSIZE;
    std::bitset<WAVEFRONTBITSIZE> newBS = (unsigned) dir;
    backTraceBuffer_ |= newBS;
    return retBS;
  }
  void setSrcTaperBox(const frBox3D* b) { srcTaperBox_ = b; }
  const frBox3D* getSrcTaperBox() const { return srcTaperBox_; }
  void setId(const frUInt4 in) { id_ = in; }
  void setParentId(const frUInt4 in) { parent_id_ = in; }

 private:
  frMIdx xIdx_, yIdx_, zIdx_;
  frCost pathCost_;  // path cost
  frCost cost_;      // path + est cost
  frCoord vLengthX_;
  frCoord vLengthY_;
  frCoord dist_;  // to maze center
  bool prevViaUp_;
  frCoord tLength_;  // length since last turn
  std::bitset<WAVEFRONTBITSIZE> backTraceBuffer_;
  const frBox3D* srcTaperBox_ = nullptr;
  frUInt4 id_{0};
  frUInt4 parent_id_{0};
};

class myPriorityQueue : public std::priority_queue<FlexWavefrontGrid>
{
 public:
  void cleanup() { this->c.clear(); }
  void fit()
  {
    this->c.clear();
    this->c.shrink_to_fit();
  }
};

class FlexWavefront
{
 public:
  bool empty() const { return wavefrontPQ_.empty(); }
  const FlexWavefrontGrid& top() const { return wavefrontPQ_.top(); }
  void pop() { wavefrontPQ_.pop(); }
  void push(const FlexWavefrontGrid& in) { wavefrontPQ_.push(in); }
  unsigned int size() const { return wavefrontPQ_.size(); }
  void cleanup() { wavefrontPQ_.cleanup(); }
  void fit() { wavefrontPQ_.fit(); }

 private:
  myPriorityQueue wavefrontPQ_;
};
}  // namespace drt::upstream

namespace drt {

using frLayerCoordTrackPatternMap = boost::container::
    flat_map<frLayerNum, boost::container::flat_map<frCoord, frTrackPattern*>>;
using frLayerDirMap
    = boost::container::flat_map<frLayerNum, odb::dbTechLayerDir>;

class FlexDRWorker;
class AbstractDRGraphics;
class FlexGridGraph
{
 public:
  // constructors
  FlexGridGraph(frTechObject* techIn,
                utl::Logger* loggerIn,
                FlexDRWorker* workerIn,
                RouterConfiguration* router_cfg)
      : tech_(techIn),
        logger_(loggerIn),
        drWorker_(workerIn),
        router_cfg_(router_cfg),
        ap_locs_(techIn->getTopLayerNum() + 1)
  {
  }
  // getters
  frTechObject* getTech() const { return tech_; }
  FlexDRWorker* getDRWorker() const { return drWorker_; }

  // unsafe access, no check
  bool isBlocked(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir) const
  {
    correct(x, y, z, dir);
    if (isValid(x, y, z)) {
      const Node& node = nodes_[getIdx(x, y, z)];
      switch (dir) {
        case frDirEnum::E:
          return node.isBlockedEast;
        case frDirEnum::N:
          return node.isBlockedNorth;
        case frDirEnum::U:
          return node.isBlockedUp;
        default:
          return false;
      }
    } else {
      return false;
    }
  }
  // unsafe access, no check
  bool isSVia(frMIdx x, frMIdx y, frMIdx z) const
  {
    return costs_[getIdx(x, y, z)].hasSpecialVia;
  }
  bool isSVia(frMIdx idx) const { return costs_[idx].hasSpecialVia; }
  // True when a via edge leaves the node upward: via costs are read only at
  // such nodes.
  bool hasUpEdge(frMIdx idx) const
  {
    return (nodes_[idx].adjEdgeMask & kEdgeU) != 0;
  }
  // unsafe access, no check
  bool hasGridCostE(frMIdx x, frMIdx y, frMIdx z) const
  {
    return costs_[getIdx(x, y, z)].hasGridCostEast;
  }
  // unsafe access, no check
  bool hasGridCostN(frMIdx x, frMIdx y, frMIdx z) const
  {
    return costs_[getIdx(x, y, z)].hasGridCostNorth;
  }
  // unsafe access, no check
  bool hasGridCostU(frMIdx x, frMIdx y, frMIdx z) const
  {
    return costs_[getIdx(x, y, z)].hasGridCostUp;
  }

  // unsafe access, no check
  bool hasApCostE(frMIdx x, frMIdx y, frMIdx z) const
  {
    return costs_[getIdx(x, y, z)].hasApCostEast;
  }
  // unsafe access, no check
  bool hasApCostN(frMIdx x, frMIdx y, frMIdx z) const
  {
    return costs_[getIdx(x, y, z)].hasApCostNorth;
  }
  // unsafe access, no check
  bool hasApCostU(frMIdx x, frMIdx y, frMIdx z) const
  {
    return costs_[getIdx(x, y, z)].hasApCostUp;
  }

  void getBBox(odb::Rect& in) const
  {
    if (!xCoords_.empty() && !yCoords_.empty()) {
      in.init(
          xCoords_.front(), yCoords_.front(), xCoords_.back(), yCoords_.back());
    }
  }
  void getDim(frMIdx& xDim, frMIdx& yDim, frMIdx& zDim) const
  {
    xDim = xCoords_.size();
    yDim = yCoords_.size();
    zDim = zCoords_.size();
  }
  // unsafe access
  odb::Point& getPoint(odb::Point& in, frMIdx x, frMIdx y) const
  {
    in = {xCoords_[x], yCoords_[y]};
    return in;
  }
  // unsafe access
  frLayerNum getLayerNum(frMIdx z) const { return zCoords_[z]; }

  // unsafe access
  frLayerNum getMinLayerNum() const { return zCoords_.front(); }
  frLayerNum getMaxLayerNum() const { return zCoords_.back(); }

  bool hasMazeXIdx(frCoord in) const
  {
    return std::ranges::binary_search(xCoords_, in);
  }
  bool hasMazeYIdx(frCoord in) const
  {
    return std::ranges::binary_search(yCoords_, in);
  }
  bool hasMazeZIdx(frLayerNum in) const
  {
    return std::ranges::binary_search(zCoords_, in);
  }
  bool hasIdx(const odb::Point& p, frLayerNum lNum) const
  {
    return (hasMazeXIdx(p.x()) && hasMazeYIdx(p.y()) && hasMazeZIdx(lNum));
  }
  bool hasMazeIdx(const odb::Point& p, frLayerNum lNum) const
  {
    return (hasMazeXIdx(p.x()) && hasMazeYIdx(p.y()) && hasMazeZIdx(lNum));
  }
  frMIdx getMazeXIdx(frCoord in) const
  {
    auto it = std::ranges::lower_bound(xCoords_, in);
    return it - xCoords_.begin();
  }
  frMIdx getMazeYIdx(frCoord in) const
  {
    auto it = std::ranges::lower_bound(yCoords_, in);
    return it - yCoords_.begin();
  }
  frMIdx getMazeZIdx(frLayerNum in) const
  {
    auto it = std::ranges::lower_bound(zCoords_, in);
    return it - zCoords_.begin();
  }
  FlexMazeIdx& getMazeIdx(FlexMazeIdx& mIdx,
                          const odb::Point& p,
                          frLayerNum layerNum) const
  {
    mIdx.set(getMazeXIdx(p.x()), getMazeYIdx(p.y()), getMazeZIdx(layerNum));
    return mIdx;
  }

  enum getIdxBox_EnclosureType
  {
    uncertain,  // output box may enclose or be enclosed by box (uncertain
                // behavior). (output box == imaginary box (in frCoords) created
                // by mIdx1 and mIdx2)
    enclose,    // ensures output box encloses box
    isEnclosed  // ensures output box is enclosed by box
  };

  void getIdxBox(FlexMazeIdx& mIdx1,
                 FlexMazeIdx& mIdx2,
                 const odb::Rect& box,
                 getIdxBox_EnclosureType enclosureOption = uncertain) const
  {
    mIdx1.set(std::ranges::lower_bound(xCoords_, box.xMin()) - xCoords_.begin(),
              std::ranges::lower_bound(yCoords_, box.yMin()) - yCoords_.begin(),
              mIdx1.z());
    if (enclosureOption == 1) {
      if (xCoords_[mIdx1.x()] > box.xMin()) {
        mIdx1.setX(std::max(0, mIdx1.x() - 1));
      }
      if (yCoords_[mIdx1.y()] > box.yMin()) {
        mIdx1.setY(std::max(0, mIdx1.y() - 1));
      }
    }
    const int ux
        = std::ranges::upper_bound(xCoords_, box.xMax()) - xCoords_.begin();
    const int uy
        = std::ranges::upper_bound(yCoords_, box.yMax()) - yCoords_.begin();
    mIdx2.set(
        frMIdx(std::max(0, ux - 1)), frMIdx(std::max(0, uy - 1)), mIdx2.z());
    if (enclosureOption == 2) {
      if (xCoords_[mIdx2.x()] > box.xMax()) {
        mIdx2.setX(std::max(0, mIdx2.x() - 1));
      }
      if (yCoords_[mIdx2.y()] > box.yMax()) {
        mIdx2.setY(std::max(0, mIdx2.y() - 1));
      }
    }
  }
  // Like getIdxBox, but narrowed to the nodes that have state. The result is
  // empty (mIdx2 below mIdx1) when the box covers none of them.
  void getNodeIdxBox(FlexMazeIdx& mIdx1,
                     FlexMazeIdx& mIdx2,
                     const odb::Rect& box,
                     getIdxBox_EnclosureType enclosureOption = uncertain) const;
  // Gets the x and y index range of the nodes that have state, both ends
  // included. The z members are left alone.
  void getNodeRange(FlexMazeIdx& mIdx1, FlexMazeIdx& mIdx2) const;
  frCoord getZHeight(frMIdx in) const { return zHeights_[in]; }
  odb::dbTechLayerDir getZDir(frMIdx in) const
  {
    return layerRouteDirections_[in];
  }
  int getLayerCount() { return zCoords_.size(); }
  bool hasEdge(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir) const
  {
    if (dir == frDirEnum::UNKNOWN || !isValid(x, y, z)) {
      return false;
    }
    return (nodes_[getIdx(x, y, z)].adjEdgeMask
            & (uint8_t{1} << (static_cast<int>(dir) - 1)))
           != 0;
  }
  bool hasGridCost(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir) const
  {
    bool sol = false;
    correct(x, y, z, dir);
    switch (dir) {
      case frDirEnum::E:
        sol = hasGridCostE(x, y, z);
        break;
      case frDirEnum::N:
        sol = hasGridCostN(x, y, z);
        break;
      default:
        sol = hasGridCostU(x, y, z);
    }
    return sol;
  }
  bool hasApCost(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir) const
  {
    bool sol = false;
    correct(x, y, z, dir);
    switch (dir) {
      case frDirEnum::E:
        sol = hasApCostE(x, y, z);
        break;
      case frDirEnum::N:
        sol = hasApCostN(x, y, z);
        break;
      default:
        sol = hasApCostU(x, y, z);
    }
    return sol;
  }
  // gets fixed shape cost in the adjacent node following dir
  frUInt4 getFixedShapeCostAdj(frMIdx x,
                               frMIdx y,
                               frMIdx z,
                               frDirEnum dir,
                               bool consider_ndr) const
  {
    frUInt4 sol = 0;
    if (dir != frDirEnum::D && dir != frDirEnum::U) {
      reverse(x, y, z, dir);
      const NodeCosts& node = costs_[getIdx(x, y, z)];
      if (dir == frDirEnum::W || dir == frDirEnum::E) {
        if (consider_ndr) {
          sol = std::max(node.fixedShapeCostPlanarHorz,
                         node.fixedShapeCostPlanarHorzNDR);
        } else {
          sol = node.fixedShapeCostPlanarHorz;
        }
      } else {
        if (consider_ndr) {
          sol = std::max(node.fixedShapeCostPlanarVert,
                         node.fixedShapeCostPlanarVertNDR);
        } else {
          sol = node.fixedShapeCostPlanarVert;
        }
      }
    } else {
      correct(x, y, z, dir);
      const NodeCosts& node = costs_[getIdx(x, y, z)];
      if (isOverrideShapeCost(x, y, z, dir)) {
        sol = 0;
      } else {
        if (consider_ndr) {
          sol = std::max(node.fixedShapeCostVia, node.fixedShapeCostViaNDR);
        } else {
          sol = node.fixedShapeCostVia;
        }
      }
    }
    return (sol);
  }
  bool hasFixedShapeCostAdj(frMIdx x,
                            frMIdx y,
                            frMIdx z,
                            frDirEnum dir,
                            bool consider_ndr = false) const
  {
    return getFixedShapeCostAdj(x, y, z, dir, consider_ndr);
  }
  bool isOverrideShapeCost(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir) const
  {
    if (dir != frDirEnum::D && dir != frDirEnum::U) {
      return false;
    }
    correct(x, y, z, dir);
    auto idx = getIdx(x, y, z);
    return costs_[idx].overrideShapeCostVia;
  }
  // gets route shape cost in the adjacent node following dir
  frUInt4 getRouteShapeCostAdj(frMIdx x,
                               frMIdx y,
                               frMIdx z,
                               frDirEnum dir,
                               bool consider_ndr) const
  {
    frUInt4 sol = 0;
    if (dir != frDirEnum::D && dir != frDirEnum::U) {
      reverse(x, y, z, dir);
      auto idx = getIdx(x, y, z);
      if (consider_ndr) {
        sol = std::max(costs_[idx].routeShapeCostPlanar,
                       costs_[idx].routeShapeCostPlanarNDR);
      } else {
        sol = costs_[idx].routeShapeCostPlanar;
      }
    } else {
      correct(x, y, z, dir);
      auto idx = getIdx(x, y, z);
      if (consider_ndr) {
        sol = std::max(costs_[idx].routeShapeCostVia,
                       costs_[idx].routeShapeCostViaNDR);
      } else {
        sol = costs_[idx].routeShapeCostVia;
      }
    }
    return (sol);
  }
  bool hasRouteShapeCostAdj(frMIdx x,
                            frMIdx y,
                            frMIdx z,
                            frDirEnum dir,
                            bool consider_ndr = false) const
  {
    return getRouteShapeCostAdj(x, y, z, dir, consider_ndr);
  }
  // gets marker cost in the adjacent node following dir
  frUInt4 getMarkerCostAdj(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir) const
  {
    frUInt4 sol = 0;
    // old
    if (dir != frDirEnum::D && dir != frDirEnum::U) {
      reverse(x, y, z, dir);
      auto idx = getIdx(x, y, z);
      sol += costs_[idx].markerCostPlanar;
    } else {
      correct(x, y, z, dir);
      auto idx = getIdx(x, y, z);
      sol += costs_[idx].markerCostVia;
    }
    return (sol);
  }
  bool hasMarkerCostAdj(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir) const
  {
    return getMarkerCostAdj(x, y, z, dir);
  }
  frCoord xCoord(frMIdx x) const { return xCoords_[x]; }
  frCoord yCoord(frMIdx y) const { return yCoords_[y]; }
  // unsafe access
  frCoord getEdgeLength(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir) const
  {
    frCoord sol = 0;
    correct(x, y, z, dir);
    // if (isValid(x, y, z, dir)) {
    switch (dir) {
      case frDirEnum::E:
        sol = xCoords_[x + 1] - xCoords_[x];
        break;
      case frDirEnum::N:
        sol = yCoords_[y + 1] - yCoords_[y];
        break;
      case frDirEnum::U:
        sol = zHeights_[z + 1] - zHeights_[z];
        break;
      default:;
    }
    //}
    return sol;
  }
  bool isEdgeInBox(frMIdx x,
                   frMIdx y,
                   frMIdx z,
                   frDirEnum dir,
                   const odb::Rect& box,
                   bool initDR) const
  {
    bool sol = false;
    correct(x, y, z, dir);
    if (isValid(x, y, z, dir)) {
      auto x1 = x;
      auto y1 = y;
      auto z1 = z;
      reverse(x1, y1, z1, dir);
      odb::Point pt, pt1;
      getPoint(pt, x, y);
      getPoint(pt1, x1, y1);
      sol = box.intersects(pt) && box.intersects(pt1);
    } else {
      sol = false;
    }
    return sol;
  }
  // setters
  void setLogger(utl::Logger* loggerIn) { logger_ = loggerIn; }
  bool addEdge(frMIdx x,
               frMIdx y,
               frMIdx z,
               frDirEnum dir,
               const odb::Rect& box,
               bool initDR)
  {
    bool sol = false;
    if (!isEdgeInBox(x, y, z, dir, box, initDR)) {
      sol = false;
    } else {
      correct(x, y, z, dir);
      if (isValid(x, y, z, dir) && marking_lines_) {
        markLineStored(x, y, z);
        reverse(x, y, z, dir);
        markLineStored(x, y, z);
        sol = true;
      } else if (isValid(x, y, z, dir)) {
        Node& node = nodes_[getIdx(x, y, z)];
        switch (dir) {
          case frDirEnum::E:
            node.adjEdgeMask |= kEdgeE;
            nodes_[getIdx(x + 1, y, z)].adjEdgeMask |= kEdgeW;
            sol = true;
            break;
          case frDirEnum::N:
            node.adjEdgeMask |= kEdgeN;
            nodes_[getIdx(x, y + 1, z)].adjEdgeMask |= kEdgeS;
            sol = true;
            break;
          case frDirEnum::U:
            node.adjEdgeMask |= kEdgeU;
            nodes_[getIdx(x, y, z + 1)].adjEdgeMask |= kEdgeD;
            sol = true;
            break;
          default:;
        }
      } else {
        // std::cout <<"not valid edge";
      }
    }
    return sol;
  }
  bool removeEdge(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir)
  {
    bool sol = false;
    correct(x, y, z, dir);
    if (isValid(x, y, z, dir)) {
      Node& node = nodes_[getIdx(x, y, z)];
      switch (dir) {
        case frDirEnum::E:
          node.adjEdgeMask &= ~kEdgeE;
          nodes_[getIdx(x + 1, y, z)].adjEdgeMask &= ~kEdgeW;
          sol = true;
          break;
        case frDirEnum::N:
          node.adjEdgeMask &= ~kEdgeN;
          nodes_[getIdx(x, y + 1, z)].adjEdgeMask &= ~kEdgeS;
          sol = true;
          break;
        case frDirEnum::U:
          node.adjEdgeMask &= ~kEdgeU;
          nodes_[getIdx(x, y, z + 1)].adjEdgeMask &= ~kEdgeD;
          sol = true;
          break;
        default:;
      }
    }
    return sol;
  }
  void setBlocked(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir)
  {
    correct(x, y, z, dir);
    if (isValid(x, y, z)) {
      Node& node = nodes_[getIdx(x, y, z)];
      switch (dir) {
        case frDirEnum::E:
          node.isBlockedEast = true;
          break;
        case frDirEnum::N:
          node.isBlockedNorth = true;
          break;
        case frDirEnum::U:
          node.isBlockedUp = true;
          break;
        default:;
      }
    }
  }
  void resetBlocked(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir)
  {
    correct(x, y, z, dir);
    if (isValid(x, y, z)) {
      Node& node = nodes_[getIdx(x, y, z)];
      switch (dir) {
        case frDirEnum::E:
          node.isBlockedEast = false;
          break;
        case frDirEnum::N:
          node.isBlockedNorth = false;
          break;
        case frDirEnum::U:
          node.isBlockedUp = false;
          break;
        default:;
      }
    }
  }
  void addRouteShapeCostPlanar(frMIdx idx, bool ndr = false)
  {
    NodeCosts& costs = costs_[idx];
    Node& node = nodes_[idx];
    if (ndr) {
      costs.routeShapeCostPlanarNDR
          = addToByte(costs.routeShapeCostPlanarNDR, 1);
      node.routeShapeCostPlanarNDR = costs.routeShapeCostPlanarNDR != 0;
    } else {
      costs.routeShapeCostPlanar = addToByte(costs.routeShapeCostPlanar, 1);
      node.routeShapeCostPlanar = costs.routeShapeCostPlanar != 0;
    }
  }
  void addRouteShapeCostVia(frMIdx idx, bool ndr = false)
  {
    NodeCosts& costs = costs_[idx];
    Node& node = nodes_[idx];
    if (ndr) {
      costs.routeShapeCostViaNDR = addToByte(costs.routeShapeCostViaNDR, 1);
      node.routeShapeCostViaNDR = costs.routeShapeCostViaNDR != 0;
    } else {
      costs.routeShapeCostVia = addToByte(costs.routeShapeCostVia, 1);
      node.routeShapeCostVia = costs.routeShapeCostVia != 0;
    }
  }
  void subRouteShapeCostPlanar(frMIdx idx, bool ndr = false)
  {
    NodeCosts& costs = costs_[idx];
    Node& node = nodes_[idx];
    if (ndr) {
      costs.routeShapeCostPlanarNDR
          = subFromByte(costs.routeShapeCostPlanarNDR, 1);
      node.routeShapeCostPlanarNDR = costs.routeShapeCostPlanarNDR != 0;
    } else {
      costs.routeShapeCostPlanar = subFromByte(costs.routeShapeCostPlanar, 1);
      node.routeShapeCostPlanar = costs.routeShapeCostPlanar != 0;
    }
  }
  void subRouteShapeCostVia(frMIdx idx, bool ndr = false)
  {
    NodeCosts& costs = costs_[idx];
    Node& node = nodes_[idx];
    if (ndr) {
      costs.routeShapeCostViaNDR = subFromByte(costs.routeShapeCostViaNDR, 1);
      node.routeShapeCostViaNDR = costs.routeShapeCostViaNDR != 0;
    } else {
      costs.routeShapeCostVia = subFromByte(costs.routeShapeCostVia, 1);
      node.routeShapeCostVia = costs.routeShapeCostVia != 0;
    }
  }
  void resetRouteShapeCostVia(frMIdx idx, bool ndr = false)
  {
    NodeCosts& costs = costs_[idx];
    Node& node = nodes_[idx];
    if (ndr) {
      costs.routeShapeCostViaNDR = 0;
      node.routeShapeCostViaNDR = costs.routeShapeCostViaNDR != 0;
    } else {
      costs.routeShapeCostVia = 0;
      node.routeShapeCostVia = costs.routeShapeCostVia != 0;
    }
  }
  void addMarkerCostPlanar(frMIdx x, frMIdx y, frMIdx z)
  {
    if (!isValid(x, y, z)) {
      return;
    }
    const frMIdx idx = getIdx(x, y, z);
    NodeCosts& costs = costs_[idx];
    Node& node = nodes_[idx];
    costs.markerCostPlanar = addToByte(costs.markerCostPlanar, 10);
    node.markerCostPlanar = costs.markerCostPlanar != 0;
  }
  void addMarkerCostVia(frMIdx x, frMIdx y, frMIdx z)
  {
    if (!isValid(x, y, z)) {
      return;
    }
    const frMIdx idx = getIdx(x, y, z);
    NodeCosts& costs = costs_[idx];
    Node& node = nodes_[idx];
    costs.markerCostVia = addToByte(costs.markerCostVia, 10);
    node.markerCostVia = costs.markerCostVia != 0;
  }
  void addMarkerCost(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir)
  {
    correct(x, y, z, dir);
    if (isValid(x, y, z)) {
      const frMIdx idx = getIdx(x, y, z);
      NodeCosts& costs = costs_[idx];
      Node& node = nodes_[idx];
      switch (dir) {
        case frDirEnum::E:
        case frDirEnum::N:
          costs.markerCostPlanar = addToByte(costs.markerCostPlanar, 10);
          node.markerCostPlanar = costs.markerCostPlanar != 0;
          break;
        case frDirEnum::U:
          costs.markerCostVia = addToByte(costs.markerCostVia, 10);
          node.markerCostVia = costs.markerCostVia != 0;
          break;
        default:;
      }
    }
  }
  bool decayMarkerCostPlanar(frMIdx x, frMIdx y, frMIdx z, float d)
  {
    if (!isValid(x, y, z)) {
      return true;
    }
    auto idx = getIdx(x, y, z);
    NodeCosts& costs = costs_[idx];
    Node& node = nodes_[idx];
    int currCost = costs.markerCostPlanar;
    currCost *= d;
    currCost = std::max(0, currCost);
    costs.markerCostPlanar = currCost;
    node.markerCostPlanar = costs.markerCostPlanar != 0;
    return (currCost == 0);
  }
  bool decayMarkerCostVia(frMIdx x, frMIdx y, frMIdx z, float d)
  {
    if (!isValid(x, y, z)) {
      return true;
    }
    auto idx = getIdx(x, y, z);
    NodeCosts& costs = costs_[idx];
    Node& node = nodes_[idx];
    int currCost = costs.markerCostVia;
    currCost *= d;
    currCost = std::max(0, currCost);
    costs.markerCostVia = currCost;
    node.markerCostVia = costs.markerCostVia != 0;
    return (currCost == 0);
  }
  bool decayMarkerCostPlanar(frMIdx x, frMIdx y, frMIdx z)
  {
    if (!isValid(x, y, z)) {
      return true;
    }
    auto idx = getIdx(x, y, z);
    NodeCosts& costs = costs_[idx];
    Node& node = nodes_[idx];
    int currCost = costs.markerCostPlanar;
    currCost--;
    currCost = std::max(0, currCost);
    costs.markerCostPlanar = currCost;
    node.markerCostPlanar = costs.markerCostPlanar != 0;
    return (currCost == 0);
  }
  bool decayMarkerCostVia(frMIdx x, frMIdx y, frMIdx z)
  {
    if (!isValid(x, y, z)) {
      return true;
    }
    auto idx = getIdx(x, y, z);
    NodeCosts& costs = costs_[idx];
    Node& node = nodes_[idx];
    int currCost = costs.markerCostVia;
    currCost--;
    currCost = std::max(0, currCost);
    costs.markerCostVia = currCost;
    node.markerCostVia = costs.markerCostVia != 0;
    return (currCost == 0);
  }
  bool decayMarkerCost(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir, float d)
  {
    correct(x, y, z, dir);
    int currCost = 0;
    if (isValid(x, y, z)) {
      const frMIdx idx = getIdx(x, y, z);
      NodeCosts& costs = costs_[idx];
      Node& node = nodes_[idx];
      switch (dir) {
        case frDirEnum::E:
          currCost = costs.markerCostPlanar;
          currCost *= d;
          currCost = std::max(0, currCost);
          costs.markerCostPlanar = currCost;
          node.markerCostPlanar = costs.markerCostPlanar != 0;
          break;
        case frDirEnum::N:
          currCost = costs.markerCostPlanar;
          currCost *= d;
          currCost = std::max(0, currCost);
          costs.markerCostPlanar = currCost;
          node.markerCostPlanar = costs.markerCostPlanar != 0;
          break;
        case frDirEnum::U:
          currCost = costs.markerCostVia;
          currCost *= d;
          currCost = std::max(0, currCost);
          costs.markerCostVia = currCost;
          node.markerCostVia = costs.markerCostVia != 0;
          break;
        default:;
      }
    }
    return (currCost == 0);
  }
  void addFixedShapeCostPlanar(frMIdx idx, bool ndr = false)
  {
    NodeCosts& costs = costs_[idx];
    Node& node = nodes_[idx];
    if (ndr) {
      costs.fixedShapeCostPlanarHorzNDR
          = addToByte(costs.fixedShapeCostPlanarHorzNDR, 1);
      node.fixedShapeCostPlanarHorzNDR = costs.fixedShapeCostPlanarHorzNDR != 0;
      costs.fixedShapeCostPlanarVertNDR
          = addToByte(costs.fixedShapeCostPlanarVertNDR, 1);
      node.fixedShapeCostPlanarVertNDR = costs.fixedShapeCostPlanarVertNDR != 0;
    } else {
      costs.fixedShapeCostPlanarHorz
          = addToByte(costs.fixedShapeCostPlanarHorz, 1);
      node.fixedShapeCostPlanarHorz = costs.fixedShapeCostPlanarHorz != 0;
      costs.fixedShapeCostPlanarVert
          = addToByte(costs.fixedShapeCostPlanarVert, 1);
      node.fixedShapeCostPlanarVert = costs.fixedShapeCostPlanarVert != 0;
    }
  }
  void setFixedShapeCostPlanarVert(frMIdx idx, frUInt4 c, bool ndr = false)
  {
    NodeCosts& costs = costs_[idx];
    Node& node = nodes_[idx];
    if (ndr) {
      costs.fixedShapeCostPlanarVertNDR = c;
      node.fixedShapeCostPlanarVertNDR = costs.fixedShapeCostPlanarVertNDR != 0;
    } else {
      costs.fixedShapeCostPlanarVert = c;
      node.fixedShapeCostPlanarVert = costs.fixedShapeCostPlanarVert != 0;
    }
  }
  void setFixedShapeCostPlanarHorz(frMIdx idx, frUInt4 c, bool ndr = false)
  {
    NodeCosts& costs = costs_[idx];
    Node& node = nodes_[idx];
    if (ndr) {
      costs.fixedShapeCostPlanarHorzNDR = c;
      node.fixedShapeCostPlanarHorzNDR = costs.fixedShapeCostPlanarHorzNDR != 0;
    } else {
      costs.fixedShapeCostPlanarHorz = c;
      node.fixedShapeCostPlanarHorz = costs.fixedShapeCostPlanarHorz != 0;
    }
  }
  void addFixedShapeCostVia(frMIdx idx, bool ndr = false)
  {
    NodeCosts& costs = costs_[idx];
    if (ndr) {
      costs.fixedShapeCostViaNDR = addToByte(costs.fixedShapeCostViaNDR, 1);
      updateFixedShapeCostVia(idx);
    } else {
      costs.fixedShapeCostVia = addToByte(costs.fixedShapeCostVia, 1);
      updateFixedShapeCostVia(idx);
    }
  }
  void setFixedShapeCostVia(frMIdx idx, frUInt4 c, bool ndr = false)
  {
    NodeCosts& costs = costs_[idx];
    if (ndr) {
      costs.fixedShapeCostViaNDR = c;
      updateFixedShapeCostVia(idx);
    } else {
      costs.fixedShapeCostVia = c;
      updateFixedShapeCostVia(idx);
    }
  }
  void subFixedShapeCostPlanar(frMIdx idx, bool ndr = false)
  {
    NodeCosts& costs = costs_[idx];
    Node& node = nodes_[idx];
    if (ndr) {
      costs.fixedShapeCostPlanarHorzNDR
          = subFromByte(costs.fixedShapeCostPlanarHorzNDR, 1);
      node.fixedShapeCostPlanarHorzNDR = costs.fixedShapeCostPlanarHorzNDR != 0;
      costs.fixedShapeCostPlanarVertNDR
          = subFromByte(costs.fixedShapeCostPlanarVertNDR, 1);
      node.fixedShapeCostPlanarVertNDR = costs.fixedShapeCostPlanarVertNDR != 0;
    } else {
      costs.fixedShapeCostPlanarHorz
          = subFromByte(costs.fixedShapeCostPlanarHorz, 1);
      node.fixedShapeCostPlanarHorz = costs.fixedShapeCostPlanarHorz != 0;
      costs.fixedShapeCostPlanarVert
          = subFromByte(costs.fixedShapeCostPlanarVert, 1);
      node.fixedShapeCostPlanarVert = costs.fixedShapeCostPlanarVert != 0;
    }
  }
  void subFixedShapeCostVia(frMIdx idx, bool ndr = false)
  {
    NodeCosts& costs = costs_[idx];
    if (ndr) {
      costs.fixedShapeCostViaNDR = subFromByte(costs.fixedShapeCostViaNDR, 1);
      updateFixedShapeCostVia(idx);
    } else {
      costs.fixedShapeCostVia = subFromByte(costs.fixedShapeCostVia, 1);
      updateFixedShapeCostVia(idx);
    }
  }

  // unsafe access, no idx check
  void setSrc(frMIdx x, frMIdx y, frMIdx z)
  {
    const frMIdx idx = getIdx(x, y, z);
    if (!nodes_[idx].isSrc) {
      nodes_[idx].isSrc = 1;
      dirtySrcs_.push_back(idx);
    }
  }
  void setSrc(const FlexMazeIdx& mi) { setSrc(mi.x(), mi.y(), mi.z()); }
  // unsafe access, no idx check
  void setDst(frMIdx x, frMIdx y, frMIdx z)
  {
    const frMIdx idx = getIdx(x, y, z);
    if (!nodes_[idx].isDst) {
      nodes_[idx].isDst = 1;
      dirtyDsts_.push_back(idx);
    }
  }
  void setDst(const FlexMazeIdx& mi) { setDst(mi.x(), mi.y(), mi.z()); }
  // unsafe access
  void setSVia(frMIdx x, frMIdx y, frMIdx z)
  {
    costs_[getIdx(x, y, z)].hasSpecialVia = true;
  }
  void setOverrideShapeCostVia(frMIdx x, frMIdx y, frMIdx z)
  {
    const frMIdx idx = getIdx(x, y, z);
    costs_[idx].overrideShapeCostVia = true;
    updateFixedShapeCostVia(idx);
  }
  void resetOverrideShapeCostVia(frMIdx x, frMIdx y, frMIdx z)
  {
    const frMIdx idx = getIdx(x, y, z);
    costs_[idx].overrideShapeCostVia = false;
    updateFixedShapeCostVia(idx);
  }
  void setGridCost(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir)
  {
    correct(x, y, z, dir);
    if (isValid(x, y, z)) {
      const frMIdx idx = getIdx(x, y, z);
      NodeCosts& costs = costs_[idx];
      switch (dir) {
        case frDirEnum::E:
          costs.hasGridCostEast = true;
          break;
        case frDirEnum::N:
          costs.hasGridCostNorth = true;
          break;
        case frDirEnum::U:
          costs.hasGridCostUp = true;
          break;
        default:;
      }
      updateEdgeCosts(idx);
    }
  }
  void setApCost(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir)
  {
    correct(x, y, z, dir);
    if (isValid(x, y, z)) {
      const frMIdx idx = getIdx(x, y, z);
      NodeCosts& costs = costs_[idx];
      switch (dir) {
        case frDirEnum::E:
          costs.hasApCostEast = true;
          break;
        case frDirEnum::N:
          costs.hasApCostNorth = true;
          break;
        case frDirEnum::U:
          costs.hasApCostUp = true;
          break;
        default:;
      }
      updateEdgeCosts(idx);
    }
  }
  void setGridCostE(frMIdx x, frMIdx y, frMIdx z)
  {
    if (marking_lines_) {
      return;
    }
    const frMIdx idx = getIdx(x, y, z);
    costs_[idx].hasGridCostEast = true;
    nodes_[idx].hasEdgeCostEast = true;
  }
  void setGridCostN(frMIdx x, frMIdx y, frMIdx z)
  {
    if (marking_lines_) {
      return;
    }
    const frMIdx idx = getIdx(x, y, z);
    costs_[idx].hasGridCostNorth = true;
    nodes_[idx].hasEdgeCostNorth = true;
  }
  void setGridCostU(frMIdx x, frMIdx y, frMIdx z)
  {
    if (marking_lines_) {
      return;
    }
    const frMIdx idx = getIdx(x, y, z);
    costs_[idx].hasGridCostUp = true;
    nodes_[idx].hasEdgeCostUp = true;
  }
  // unsafe access, no idx check
  void resetSrc(frMIdx x, frMIdx y, frMIdx z)
  {
    nodes_[getIdx(x, y, z)].isSrc = 0;
  }
  void resetSrc(const FlexMazeIdx& mi)
  {
    nodes_[getIdx(mi.x(), mi.y(), mi.z())].isSrc = 0;
  }
  // unsafe access, no idx check
  void resetDst(frMIdx x, frMIdx y, frMIdx z)
  {
    nodes_[getIdx(x, y, z)].isDst = 0;
  }
  void resetDst(const FlexMazeIdx& mi)
  {
    nodes_[getIdx(mi.x(), mi.y(), mi.z())].isDst = 0;
  }
  void resetGridCost(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir)
  {
    correct(x, y, z, dir);
    if (isValid(x, y, z)) {
      const frMIdx idx = getIdx(x, y, z);
      NodeCosts& costs = costs_[idx];
      switch (dir) {
        case frDirEnum::E:
          costs.hasGridCostEast = false;
          break;
        case frDirEnum::N:
          costs.hasGridCostNorth = false;
          break;
        case frDirEnum::U:
          costs.hasGridCostUp = false;
          break;
        default:;
      }
      updateEdgeCosts(idx);
    }
  }
  void resetApCost(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir)
  {
    correct(x, y, z, dir);
    if (isValid(x, y, z)) {
      const frMIdx idx = getIdx(x, y, z);
      NodeCosts& costs = costs_[idx];
      switch (dir) {
        case frDirEnum::E:
          costs.hasApCostEast = false;
          break;
        case frDirEnum::N:
          costs.hasApCostNorth = false;
          break;
        case frDirEnum::U:
          costs.hasApCostUp = false;
          break;
        default:;
      }
      updateEdgeCosts(idx);
    }
  }

  bool hasGuide(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir) const
  {
    reverse(x, y, z, dir);
    return nodeHasGuide(nodes_[getIdx(x, y, z)]);
  }
  // must be safe access because idx1 and idx2 may be invalid
  void setGuide(frMIdx x1, frMIdx y1, frMIdx x2, frMIdx y2, frMIdx z)
  {
    if (!clipToNodes(x1, y1, x2, y2)) {
      return;
    }
    const uint8_t val = defaultGuide_ ? 0 : 1;
    switch (getZDir(z).getValue()) {
      case odb::dbTechLayerDir::HORIZONTAL:
        for (int i = y1; i <= y2; i++) {
          const frMIdx idx1 = getIdx(x1, i, z);
          const frMIdx idx2 = getIdx(x2, i, z);
          for (frMIdx idx = idx1; idx <= idx2; ++idx) {
            nodes_[idx].guideDiffersFromDefault = val;
          }
        }
        break;
      case odb::dbTechLayerDir::VERTICAL:
        for (int i = x1; i <= x2; i++) {
          const frMIdx idx1 = getIdx(i, y1, z);
          const frMIdx idx2 = getIdx(i, y2, z);
          for (frMIdx idx = idx1; idx <= idx2; ++idx) {
            nodes_[idx].guideDiffersFromDefault = val;
          }
        }
        break;
      case odb::dbTechLayerDir::NONE:
        std::cout << "Error: Invalid preferred direction on layer " << z << ".";
        break;
    }
  }
  void resetGuide(frMIdx x1, frMIdx y1, frMIdx x2, frMIdx y2, frMIdx z)
  {
    if (!clipToNodes(x1, y1, x2, y2)) {
      return;
    }
    const uint8_t val = defaultGuide_ ? 1 : 0;
    switch (getZDir(z).getValue()) {
      case odb::dbTechLayerDir::HORIZONTAL:
        for (int i = y1; i <= y2; i++) {
          const frMIdx idx1 = getIdx(x1, i, z);
          const frMIdx idx2 = getIdx(x2, i, z);
          for (frMIdx idx = idx1; idx <= idx2; ++idx) {
            nodes_[idx].guideDiffersFromDefault = val;
          }
        }
        break;
      case odb::dbTechLayerDir::VERTICAL:
        for (int i = x1; i <= x2; i++) {
          const frMIdx idx1 = getIdx(i, y1, z);
          const frMIdx idx2 = getIdx(i, y2, z);
          for (frMIdx idx = idx1; idx <= idx2; ++idx) {
            nodes_[idx].guideDiffersFromDefault = val;
          }
        }
        break;
      case odb::dbTechLayerDir::NONE:
        std::cout << "Error: Invalid preferred direction on layer " << z << ".";
        break;
    }
  }
  void setGraphics(AbstractDRGraphics* g) { graphics_ = g; }

  void setNDR(frNonDefaultRule* ndr) { ndr_ = ndr; }

  // Per-net multiplier on the cost of wiring against a layer's preferred
  // direction, used to implement the routing watermark of Kahng et al.,
  // "Robust IP Watermarking Methodologies for Physical Design" (ISPD'98):
  // watermark nets pay a strongly inflated grid cost on wrong-way edges, which
  // approximates the IC Craftsman "limit way = 1" rule.  A value of 1.0 (the
  // default) leaves the router's behavior unchanged.
  void setWrongWayWatermarkMultiplier(float m)
  {
    if (!isValidWatermarkStrength(m)) {
      logger_->error(
          utl::DRT, 803, "Invalid routing watermark multiplier: {}.", m);
    }
    wrong_way_watermark_multiplier_ = m;
  }
  float getWrongWayWatermarkMultiplier() const
  {
    return wrong_way_watermark_multiplier_;
  }

  // Is a move in ``dir`` on layer ``z`` against the layer's preferred
  // direction?  That is the wiring the routing watermark penalizes, and the
  // wiring its detector measures.
  bool isWrongWayEdge(frMIdx z, frDirEnum dir) const
  {
    switch (dir) {
      case frDirEnum::E:
      case frDirEnum::W:
        return getZDir(z) == odb::dbTechLayerDir::VERTICAL;
      case frDirEnum::N:
      case frDirEnum::S:
        return getZDir(z) == odb::dbTechLayerDir::HORIZONTAL;
      default:
        return false;
    }
  }

  void setDstTaperBox(frBox3D* t) { dstTaperBox_ = t; }

  frCost getCosts(frMIdx gridX,
                  frMIdx gridY,
                  frMIdx gridZ,
                  frDirEnum dir,
                  frLayer* layer,
                  bool considerNDR,
                  bool route_with_jumpers) const;
  bool useNDRCosts(const FlexWavefrontGrid& p) const;

  frNonDefaultRule* getNDR() const { return ndr_; }
  const frBox3D* getDstTaperBox() const { return dstTaperBox_; }
  // functions
  void init(const frDesign* design,
            const odb::Rect& routeBBox,
            const odb::Rect& extBBox,
            frLayerCoordTrackPatternMap& xMap,
            frLayerCoordTrackPatternMap& yMap,
            bool initDR,
            bool followGuide);
  void print() const;
  void resetStatus();
  void resetPrevNodeDir();
  void resetSrc();
  void resetDst();
  bool search(std::vector<FlexMazeIdx>& connComps,
              drPin* nextPin,
              std::vector<FlexMazeIdx>& path,
              FlexMazeIdx& ccMazeIdx1,
              FlexMazeIdx& ccMazeIdx2,
              const odb::Point& centerPt,
              std::map<FlexMazeIdx, frBox3D*>& mazeIdx2TaperBox,
              bool route_with_jumpers);
  void setCost(frUInt4 drcCostIn,
               frUInt4 markerCostIn,
               frUInt4 FixedShapeCostIn)
  {
    ggDRCCost_ = drcCostIn;
    ggMarkerCost_ = markerCostIn;
    ggFixedShapeCost_ = FixedShapeCostIn;
  }
  frCoord getHalfViaEncArea(frMIdx z, bool isLayer1) const
  {
    return (isLayer1 ? (*halfViaEncArea_)[z].first
                     : (*halfViaEncArea_)[z].second);
  }
  int nTracksX() { return xCoords_.size(); }
  int nTracksY() { return yCoords_.size(); }
  void cleanup()
  {
    nodes_.clear();
    nodes_.shrink_to_fit();
    costs_.clear();
    costs_.shrink_to_fit();
    line_base_.clear();
    line_base_.shrink_to_fit();
    line_start_.clear();
    line_start_.shrink_to_fit();
    dirtyPrevDirs_.clear();
    dirtyPrevDirs_.shrink_to_fit();
    dirtySrcs_.clear();
    dirtySrcs_.shrink_to_fit();
    dirtyDsts_.clear();
    dirtyDsts_.shrink_to_fit();
    defaultGuide_ = false;
    node_x_lo_ = 0;
    node_x_hi_ = -1;
    node_y_lo_ = 0;
    node_y_hi_ = -1;
    xCoords_.clear();
    xCoords_.shrink_to_fit();
    yCoords_.clear();
    yCoords_.shrink_to_fit();
    zCoords_.clear();
    zCoords_.shrink_to_fit();
    zHeights_.clear();
    zHeights_.shrink_to_fit();
    layerRouteDirections_.clear();
    layerRouteDirections_.shrink_to_fit();
    ap_locs_.clear();
    ap_locs_.shrink_to_fit();
    wavefront_.cleanup();
    wavefront_.fit();
  }

  void printNode(frMIdx x, frMIdx y, frMIdx z)
  {
    const Node& n = nodes_[getIdx(x, y, z)];
    const NodeCosts& c = costs_[getIdx(x, y, z)];
    std::cout << "\nNode ( " << x << " " << y << " " << z << " ) (idx) / "
              << " ( " << xCoords_[x] << " " << yCoords_[y] << " ) (coords)\n";
    std::cout << "hasEastEdge " << ((n.adjEdgeMask & kEdgeE) != 0) << "\n";
    std::cout << "hasNorthEdge " << ((n.adjEdgeMask & kEdgeN) != 0) << "\n";
    std::cout << "hasUpEdge " << ((n.adjEdgeMask & kEdgeU) != 0) << "\n";
    std::cout << "isBlockedEast " << +n.isBlockedEast << "\n";
    std::cout << "isBlockedNorth " << +n.isBlockedNorth << "\n";
    std::cout << "isBlockedUp " << +n.isBlockedUp << "\n";
    std::cout << "hasSpecialVia " << +c.hasSpecialVia << "\n";
    std::cout << "overrideShapeCostVia " << +c.overrideShapeCostVia << "\n";
    std::cout << "hasGridCostEast " << +c.hasGridCostEast << "\n";
    std::cout << "hasGridCostNorth " << +c.hasGridCostNorth << "\n";
    std::cout << "hasGridCostUp " << +c.hasGridCostUp << "\n";
    std::cout << "routeShapeCostPlanar " << +c.routeShapeCostPlanar << "\n";
    std::cout << "routeShapeCostVia " << +c.routeShapeCostVia << "\n";
    std::cout << "markerCostPlanar " << +c.markerCostPlanar << "\n";
    std::cout << "markerCostVia " << +c.markerCostVia << "\n";
    std::cout << "fixedShapeCostVia " << +c.fixedShapeCostVia << "\n";
    std::cout << "fixedShapeCostPlanarHorz " << +c.fixedShapeCostPlanarHorz
              << "\n";
    std::cout << "fixedShapeCostPlanarVert " << +c.fixedShapeCostPlanarVert
              << "\n";
  }

  void addAccessPointLocation(frLayerNum layer_num,
                              frCoord x_coord,
                              frCoord y_coord);

  bool isAccessPointLocation(frLayerNum layer_num,
                             frCoord x_coord,
                             frCoord y_coord) const;

 private:
  frTechObject* tech_ = nullptr;
  utl::Logger* logger_ = nullptr;
  FlexDRWorker* drWorker_ = nullptr;
  RouterConfiguration* router_cfg_ = nullptr;
  AbstractDRGraphics* graphics_ = nullptr;  // owned by FlexDR

#ifdef DEBUG_DRT_UNDERFLOW
  static constexpr int cost_bits = 16;
  using CostByte = uint16_t;
  // Unstored lines share one spare line, which pools their cost counts, so
  // the underflow checks need every line stored.
  static constexpr bool kStoreAllLines = true;
#else
  static constexpr int cost_bits = 8;
  using CostByte = uint8_t;
  static constexpr bool kStoreAllLines = false;
#endif
  static constexpr uint8_t kEdgeD = 1u << (static_cast<int>(frDirEnum::D) - 1);
  static constexpr uint8_t kEdgeS = 1u << (static_cast<int>(frDirEnum::S) - 1);
  static constexpr uint8_t kEdgeW = 1u << (static_cast<int>(frDirEnum::W) - 1);
  static constexpr uint8_t kEdgeE = 1u << (static_cast<int>(frDirEnum::E) - 1);
  static constexpr uint8_t kEdgeN = 1u << (static_cast<int>(frDirEnum::N) - 1);
  static constexpr uint8_t kEdgeU = 1u << (static_cast<int>(frDirEnum::U) - 1);

  // What the maze search reads of a node, in one word: the search visits nodes
  // all over the graph and is bound by cache misses. The has*Cost and is*
  // flags derived from NodeCosts are kept in step by the setters.
  struct Node
  {
    // Mask of incident edges (D, S, W, E, N, U)
    uint32_t adjEdgeMask : 6 = 0;
    uint32_t prevDir : 3 = 0;  // A*
    uint32_t isSrc : 1 = 0;
    uint32_t isDst : 1 = 0;
    // Exactly two collinear planar edges and no via edge.
    uint32_t isPassThrough : 1 = 0;
    // XORed with defaultGuide_ so zero-initialized nodes match the default
    // without a pass over nodes_. 0 means no guide when followGuide is
    // true, or in guide when false. Read via nodeHasGuide().
    uint32_t guideDiffersFromDefault : 1 = 0;
    // True when the edge has a grid cost or an access point cost.
    uint32_t hasEdgeCostEast : 1 = 0;
    uint32_t hasEdgeCostNorth : 1 = 0;
    uint32_t hasEdgeCostUp : 1 = 0;
    uint32_t isBlockedEast : 1 = 0;
    uint32_t isBlockedNorth : 1 = 0;
    uint32_t isBlockedUp : 1 = 0;
    // True when the count of the same name in NodeCosts is not zero.
    uint32_t routeShapeCostPlanar : 1 = 0;
    uint32_t routeShapeCostVia : 1 = 0;
    uint32_t markerCostPlanar : 1 = 0;
    uint32_t markerCostVia : 1 = 0;
    uint32_t fixedShapeCostPlanarHorz : 1 = 0;
    uint32_t fixedShapeCostPlanarVert : 1 = 0;
    uint32_t routeShapeCostPlanarNDR : 1 = 0;
    uint32_t routeShapeCostViaNDR : 1 = 0;
    uint32_t fixedShapeCostPlanarHorzNDR : 1 = 0;
    uint32_t fixedShapeCostPlanarVertNDR : 1 = 0;
    // As above, but false under an overrideShapeCostVia.
    uint32_t fixedShapeCostVia : 1 = 0;
    uint32_t fixedShapeCostViaNDR : 1 = 0;
    uint32_t unused : 1 = 0;
  };
  static_assert(sizeof(Node) == 4);
  // The state of a node that the maze search does not read.
  struct NodeCosts
  {
    uint8_t hasSpecialVia : 1 = 0;
    uint8_t overrideShapeCostVia : 1 = 0;
    uint8_t hasGridCostEast : 1 = 0;
    uint8_t hasGridCostNorth : 1 = 0;
    uint8_t hasGridCostUp : 1 = 0;
    uint8_t hasApCostEast : 1 = 0;
    uint8_t hasApCostNorth : 1 = 0;
    uint8_t hasApCostUp : 1 = 0;
    CostByte routeShapeCostPlanar = 0;
    CostByte routeShapeCostVia = 0;
    CostByte markerCostPlanar = 0;
    CostByte markerCostVia = 0;
    CostByte fixedShapeCostVia = 0;
    CostByte fixedShapeCostPlanarHorz = 0;
    CostByte fixedShapeCostPlanarVert = 0;
    CostByte routeShapeCostPlanarNDR = 0;
    CostByte routeShapeCostViaNDR = 0;
    CostByte fixedShapeCostViaNDR = 0;
    CostByte fixedShapeCostPlanarHorzNDR = 0;
    CostByte fixedShapeCostPlanarVertNDR = 0;
  };
  void updateFixedShapeCostVia(frMIdx idx)
  {
    const NodeCosts& costs = costs_[idx];
    Node& node = nodes_[idx];
    node.fixedShapeCostVia
        = !costs.overrideShapeCostVia && costs.fixedShapeCostVia != 0;
    node.fixedShapeCostViaNDR
        = !costs.overrideShapeCostVia && costs.fixedShapeCostViaNDR != 0;
  }
  void updateEdgeCosts(frMIdx idx)
  {
    const NodeCosts& costs = costs_[idx];
    Node& node = nodes_[idx];
    node.hasEdgeCostEast = costs.hasGridCostEast | costs.hasApCostEast;
    node.hasEdgeCostNorth = costs.hasGridCostNorth | costs.hasApCostNorth;
    node.hasEdgeCostUp = costs.hasGridCostUp | costs.hasApCostUp;
  }
  bool nodeHasGuide(const Node& node) const
  {
    return static_cast<bool>(node.guideDiffersFromDefault) ^ defaultGuide_;
  }
  // The per-node arrays hold the nodes of the route box and one more on each
  // side in x and y, which is as far as a read from a route-box node reaches.
  // The coordinate vectors span the ext box, so maze indices outside this range
  // name a location that has no node.
  frVector<Node> nodes_;
  frVector<NodeCosts> costs_;  // indexed like nodes_
  // The nodes of a layer lie on lines along its preferred direction: rows on a
  // horizontal layer and columns on a vertical one. Only lines that have an
  // edge store state, unless kStoreAllLines. line_start_[line_base_[z] + line]
  // is the index of the line's first node. Every unstored line shares the spare
  // line at spare_line_start_, whose state is never read for a node with an
  // edge.
  std::vector<frMIdx> line_base_;
  std::vector<frMIdx> line_start_;
  frMIdx spare_line_start_ = 0;
  // While true, addEdge only records the lines its edge touches.
  bool marking_lines_ = false;
  bool defaultGuide_ = false;
  std::vector<frMIdx> dirtyPrevDirs_;
  std::vector<frMIdx> dirtySrcs_;
  std::vector<frMIdx> dirtyDsts_;
  // The x and y index range of the nodes, both ends included.
  frMIdx node_x_lo_ = 0;
  frMIdx node_x_hi_ = -1;
  frMIdx node_y_lo_ = 0;
  frMIdx node_y_hi_ = -1;
  frVector<frCoord> xCoords_;
  frVector<frCoord> yCoords_;
  frVector<frLayerNum> zCoords_;
  frVector<frCoord> zHeights_;  // accumulated Z diff
  std::vector<odb::dbTechLayerDir> layerRouteDirections_;
  odb::Rect dieBox_;
  frUInt4 ggDRCCost_ = 0;
  frUInt4 ggMarkerCost_ = 0;
  frUInt4 ggFixedShapeCost_ = 0;
  // Watermark: multiplier on wrong-way edges of the net currently being
  // routed.  1.0 = no change.  See setWrongWayWatermarkMultiplier().
  float wrong_way_watermark_multiplier_ = 1.0f;
  // temporary variables
  FlexWavefront wavefront_;
  const std::vector<std::pair<frCoord, frCoord>>* halfViaEncArea_
      = nullptr;  // std::pair<layer1area, layer2area>
  // ndr related
  frNonDefaultRule* ndr_ = nullptr;
  const frBox3D* dstTaperBox_
      = nullptr;  // taper box for the current dest pin in the search

  // locations of access points. The vector is indexed by layer number.
  frVector<std::set<odb::Point>> ap_locs_;
  std::ofstream dump_file_;
  bool debug_{false};
  upstream::FlexWavefront* up_wavefront_ = nullptr;
  int verify_ = 0;
  int verify_fallback_ = 0;
  std::optional<upstream::FlexWavefrontGrid> expandUp(
    upstream::FlexWavefrontGrid& currGrid,
    const Node& currNode,
    const Node& nextNode,
    frMIdx gridX,
    frMIdx gridY,
    frMIdx gridZ,
    frCoord edgeLength,
    frLayer* layer,
    const frDirEnum& dir,
    const FlexMazeIdx& dstMazeIdx1,
    const FlexMazeIdx& dstMazeIdx2,
    const odb::Point& centerPt,
    bool route_with_jumpers);
  std::optional<upstream::FlexWavefrontGrid> expandWavefrontUp(
    upstream::FlexWavefrontGrid& currGrid,
    frMIdx currNodeIdx,
    const FlexMazeIdx& dstMazeIdx1,
    const FlexMazeIdx& dstMazeIdx2,
    const odb::Point& centerPt,
    bool route_with_jumpers);
  frCost getEstCostUp(const FlexMazeIdx& next,
                                 const FlexMazeIdx& dstMazeIdx1,
                                 const FlexMazeIdx& dstMazeIdx2,
                                 const frDirEnum& dir,
                                 frCoord edgeLength) const;
  frDirEnum getLastDirUp(
    const std::bitset<WAVEFRONTBITSIZE>& buffer) const;
  frCost getNextPathCostUp(const upstream::FlexWavefrontGrid& currGrid,
                                      const Node& currNode,
                                      const Node& nextNode,
                                      const frDirEnum& dir,
                                      const FlexMazeIdx& stop,
                                      frCoord edgeLength,
                                      frLayer* layer,
                                      bool route_with_jumpers) const;
  template <bool kWatermark>
frCost getNextPathCostImplUp(const upstream::FlexWavefrontGrid& currGrid,
                                          const Node& currNode,
                                          const Node& nextNode,
                                          const frDirEnum& dir,
                                          const FlexMazeIdx& stop,
                                          frCoord edgeLength,
                                          frLayer* layer,
                                          bool route_with_jumpers) const;
  template <bool kWatermark>
void addPassThroughCostsUp(
    std::conditional_t<kWatermark, uint64_t, frCost>& pathCost,
    const upstream::FlexWavefrontGrid& currGrid,
    const frDirEnum dir,
    const FlexMazeIdx& stop,
    frLayer* layer,
    const bool route_with_jumpers) const;
  template <bool kWatermark>
frCost getNodeEdgeCostUp(const Node& currNode,
                                      const Node& nextNode,
                                      frDirEnum dir,
                                      frMIdx gridZ,
                                      frCoord edgeLength,
                                      frLayer* layer,
                                      bool considerNDR,
                                      bool route_with_jumpers) const;
  bool useNDRCostsUp(const upstream::FlexWavefrontGrid& p) const;
  FlexMazeIdx getTailIdxUp(const FlexMazeIdx& currIdx,
                                      const upstream::FlexWavefrontGrid& currGrid) const;
  void traceBackPathUp(const upstream::FlexWavefrontGrid& currGrid,
                                  std::vector<FlexMazeIdx>& path,
                                  std::vector<FlexMazeIdx>& root,
                                  FlexMazeIdx& ccMazeIdx1,
                                  FlexMazeIdx& ccMazeIdx2) const;
  upstream::FlexWavefrontGrid takeNextUp(
    std::optional<upstream::FlexWavefrontGrid>& bypass);
  bool searchUp(std::vector<FlexMazeIdx>& connComps,
                           drPin* nextPin,
                           std::vector<FlexMazeIdx>& path,
                           FlexMazeIdx& ccMazeIdx1,
                           FlexMazeIdx& ccMazeIdx2,
                           const odb::Point& centerPt,
                           std::map<FlexMazeIdx, frBox3D*>& mazeIdx2TaperBox,
                           bool route_with_jumpers);
  frUInt4 curr_id_{1};

  void printExpansion(const FlexWavefrontGrid& currGrid,
                      const std::string& keyword);
  // unsafe access, no idx check
  void setPrevAstarNodeDir(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir)
  {
    const frMIdx idx = getIdx(x, y, z);
    if (nodes_[idx].prevDir == 0 && dir != frDirEnum::UNKNOWN) {
      dirtyPrevDirs_.push_back(idx);
    }
    nodes_[idx].prevDir = static_cast<uint8_t>(dir);
  }

  // unsafe access, no check
  frDirEnum getPrevAstarNodeDir(const FlexMazeIdx& idx) const
  {
    return static_cast<frDirEnum>(
        nodes_[getIdx(idx.x(), idx.y(), idx.z())].prevDir);
  }

  // unsafe access, no check
  bool isSrc(frMIdx x, frMIdx y, frMIdx z) const
  {
    return nodes_[getIdx(x, y, z)].isSrc != 0;
  }
  // unsafe access, no check
  bool isDst(frMIdx x, frMIdx y, frMIdx z) const
  {
    return nodes_[getIdx(x, y, z)].isDst != 0;
  }
  bool isDst(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir) const
  {
    getNextGrid(x, y, z, dir);
    return nodes_[getIdx(x, y, z)].isDst != 0;
  }

  // internal getters
  // unsafe access, the node must exist (see isValid)
  // Nodes on lines without stored state share the nodes of the spare line.
  frMIdx getIdx(frMIdx xIdx, frMIdx yIdx, frMIdx zIdx) const
  {
    const frMIdx x = xIdx - node_x_lo_;
    const frMIdx y = yIdx - node_y_lo_;
    const bool horz = getZDir(zIdx) == odb::dbTechLayerDir::HORIZONTAL;
    return line_start_[line_base_[zIdx] + (horz ? y : x)] + (horz ? x : y);
  }
  // Records that the line through (x, y, z) along the layer's preferred
  // direction needs stored state.
  void markLineStored(frMIdx x, frMIdx y, frMIdx z);
  // Sets line_base_ and clears line_start_ for the current node range.
  void initLineTables();
  // Narrows an x and y index range to the nodes that have state. Returns false
  // when none are left.
  bool clipToNodes(frMIdx& x1, frMIdx& y1, frMIdx& x2, frMIdx& y2) const;

  frUInt4 addToByte(frUInt4 augend, frUInt4 summand)
  {
    frUInt4 result = augend + summand;
    constexpr frUInt4 limit = (1u << cost_bits) - 1;
#ifdef DEBUG_DRT_UNDERFLOW
    if (result > limit) {
      logger_->error(utl::DRT, 550, "addToByte overflow");
    }
#else
    result = std::min(result, limit);
#endif
    return result;
  }

  frUInt4 subFromByte(frUInt4 minuend, frUInt4 subtrahend)
  {
#ifdef DEBUG_DRT_UNDERFLOW
    if (subtrahend > minuend) {
      logger_->error(utl::DRT, 551, "subFromByte underflow");
    }
#endif
    return std::max((int) (minuend - subtrahend), 0);
  }

  // internal utility
  static frDirEnum oppositeDir(frDirEnum dir)
  {
    static_assert(int(frDirEnum::D) + int(frDirEnum::U) == 7
                  && int(frDirEnum::S) + int(frDirEnum::N) == 7
                  && int(frDirEnum::W) + int(frDirEnum::E) == 7);
    return dir == frDirEnum::UNKNOWN ? dir
                                     : static_cast<frDirEnum>(7 - int(dir));
  }

  void correct(frMIdx& x, frMIdx& y, frMIdx& z, frDirEnum& dir) const
  {
    bool is_w = (dir == frDirEnum::W);
    bool is_s = (dir == frDirEnum::S);
    bool is_d = (dir == frDirEnum::D);
    x -= is_w;
    y -= is_s;
    z -= is_d;
    dir = (is_w | is_s | is_d) ? oppositeDir(dir) : dir;
  }

  void reverse(frMIdx& x, frMIdx& y, frMIdx& z, frDirEnum& dir) const
  {
    x += (dir == frDirEnum::E) - (dir == frDirEnum::W);
    y += (dir == frDirEnum::N) - (dir == frDirEnum::S);
    z += (dir == frDirEnum::U) - (dir == frDirEnum::D);
    dir = oppositeDir(dir);
  }
  // True when a search step ends at the node: every node but a pass-through
  // node that is neither a source nor a destination.
  static bool isSearchStop(const Node& node)
  {
    return !node.isPassThrough || node.isSrc || node.isDst;
  }
  bool isSearchStop(frMIdx x, frMIdx y, frMIdx z) const
  {
    return isSearchStop(nodes_[getIdx(x, y, z)]);
  }
  // A search step moves one edge in z, or in x or y on to the next search
  // stop, crossing any pass-through nodes on the way.
  void getNextSearchGrid(frMIdx& gridX,
                         frMIdx& gridY,
                         frMIdx& gridZ,
                         frDirEnum dir) const;
  void getPrevSearchGrid(frMIdx& gridX,
                         frMIdx& gridY,
                         frMIdx& gridZ,
                         frDirEnum dir) const;
  // Sets isPassThrough on every node from its edges.
  void initPassThrough();
  frMIdx getLowerBoundIndex(const frVector<frCoord>& tracks, frCoord v) const;
  frMIdx getUpperBoundIndex(const frVector<frCoord>& tracks, frCoord v) const;

  void getPrevGrid(frMIdx& gridX,
                   frMIdx& gridY,
                   frMIdx& gridZ,
                   frDirEnum dir) const;
  void getNextGrid(frMIdx& gridX,
                   frMIdx& gridY,
                   frMIdx& gridZ,
                   frDirEnum dir) const;
  // True when the node has state.
  bool isValid(frMIdx x, frMIdx y, frMIdx z) const
  {
    return x >= node_x_lo_ && x <= node_x_hi_ && y >= node_y_lo_
           && y <= node_y_hi_ && z >= 0
           && z < static_cast<frMIdx>(zCoords_.size());
  }
  bool isValid(frMIdx x, frMIdx y, frMIdx z, frDirEnum dir) const
  {
    auto sol = isValid(x, y, z);
    reverse(x, y, z, dir);
    return sol && isValid(x, y, z);
  }
  // internal init utility
  void initTracks(const frDesign* design,
                  frLayerCoordTrackPatternMap& horLoc2TrackPatterns,
                  frLayerCoordTrackPatternMap& vertLoc2TrackPatterns,
                  frLayerDirMap& layerNum2PreRouteDir,
                  const odb::Rect& bbox);
  void initGrids(const frLayerCoordTrackPatternMap& xMap,
                 const frLayerCoordTrackPatternMap& yMap,
                 const frLayerDirMap& zMap,
                 const odb::Rect& routeBBox);
  // Finds the lines that can have an edge, then allocates the per-node arrays
  // for those lines.
  void initNodes(const frDesign* design,
                 const frLayerCoordTrackPatternMap& xMap,
                 const frLayerCoordTrackPatternMap& yMap,
                 const frLayerDirMap& zMap,
                 const odb::Rect& routeBBox,
                 bool initDR,
                 bool followGuide);
  // Marks every line that initEdges can give an edge, other than the edges
  // of special access points.
  void markStoredLines(const frLayerCoordTrackPatternMap& xMap,
                       const frLayerCoordTrackPatternMap& yMap,
                       const frLayerDirMap& zMap);
  // Adds via edges over each special access point, and jogs to nearby tracks
  // where a layer has no track at the point.
  void initSpecialAccessEdges(const frDesign* design,
                              frLayerCoordTrackPatternMap& xMap,
                              frLayerCoordTrackPatternMap& yMap,
                              const odb::Rect& bbox,
                              bool initDR);
  void initEdges(const frDesign* design,
                 frLayerCoordTrackPatternMap& xMap,
                 frLayerCoordTrackPatternMap& yMap,
                 const frLayerDirMap& zMap,
                 const odb::Rect& bbox,
                 bool initDR);
  // next is the node a step in dir reaches, and edgeLength the length of the
  // step's last edge.
  frCost getEstCost(const FlexMazeIdx& next,
                    const FlexMazeIdx& dstMazeIdx1,
                    const FlexMazeIdx& dstMazeIdx2,
                    const frDirEnum& dir,
                    frCoord edgeLength) const;
  frCost getNextPathCost(const FlexWavefrontGrid& currGrid,
                         const Node& currNode,
                         const Node& nextNode,
                         const frDirEnum& dir,
                         const FlexMazeIdx& stop,
                         frCoord edgeLength,
                         frLayer* layer,
                         bool route_with_jumpers) const;
  // nextNode is the node one edge from currGrid, and stop the node the step
  // ends on.
  template <bool kWatermark>
  frCost getNextPathCostImpl(const FlexWavefrontGrid& currGrid,
                             const Node& currNode,
                             const Node& nextNode,
                             const frDirEnum& dir,
                             const FlexMazeIdx& stop,
                             frCoord edgeLength,
                             frLayer* layer,
                             bool route_with_jumpers) const;
  // Adds the costs of the planar edges from the node one edge past currGrid
  // in dir up to stop, as if each were its own step.
  template <bool kWatermark>
  void addPassThroughCosts(
      std::conditional_t<kWatermark, uint64_t, frCost>& pathCost,
      const FlexWavefrontGrid& currGrid,
      frDirEnum dir,
      const FlexMazeIdx& stop,
      frLayer* layer,
      bool route_with_jumpers) const;
  template <bool kWatermark>
  frCost getNodeEdgeCost(const Node& currNode,
                         const Node& nextNode,
                         frDirEnum dir,
                         frMIdx gridZ,
                         frCoord edgeLength,
                         frLayer* layer,
                         bool considerNDR,
                         bool route_with_jumpers) const;
  // The same search as the loop in search(), on compact queue entries and on
  // costs computed once per search. It pops and expands the same entries in the
  // same order. It has no support for watermarks, the GUI or debug output.
  // Returns whether there is a path, and sets found and buffer to the entry
  // that reached the destination. Returns nothing, with the search half done,
  // when only the layout of the plain queue decides the order.
  template <bool kNdr>
  std::optional<bool> searchCompact(
      const std::vector<FlexMazeIdx>& sources,
      const std::map<FlexMazeIdx, frBox3D*>* taper_boxes,
      const FlexMazeIdx& dst_idx1,
      const FlexMazeIdx& dst_idx2,
      const odb::Point& center_pt,
      bool route_with_jumpers,
      FlexMazeIdx& found,
      BackTraceBuffer& buffer);
  // Expands the entry in slot. Returns the slot of the best successor when it
  // is to be popped next, otherwise CompactWavefront::kNone.
  template <bool kNdr>
  uint32_t expandCompact(CompactWavefront& wavefront,
                         const CompactSearch& search,
                         uint32_t slot);
  void initCompactSearch(CompactSearch& search,
                         const FlexMazeIdx& dst_idx1,
                         const FlexMazeIdx& dst_idx2,
                         const odb::Point& center_pt,
                         bool route_with_jumpers) const;
  // True when a wire at this place on the destination layer would have a
  // forbidden via spacing to the pin. See getEstCost.
  bool isForbiddenNearDst(const FlexMazeIdx& next,
                          const FlexMazeIdx& dstMazeIdx1,
                          const FlexMazeIdx& dstMazeIdx2) const;
  frDirEnum getLastDir(BackTraceBuffer buffer) const;
  void traceBackPath(const FlexWavefrontGrid& currGrid,
                     std::vector<FlexMazeIdx>& path,
                     std::vector<FlexMazeIdx>& root,
                     FlexMazeIdx& ccMazeIdx1,
                     FlexMazeIdx& ccMazeIdx2) const;
  // Expands currGrid and queues its successors. Returns the best successor
  // instead of queuing it when it would be the next one popped.
  std::optional<FlexWavefrontGrid> expandWavefront(
      FlexWavefrontGrid& currGrid,
      frMIdx currNodeIdx,
      const FlexMazeIdx& dstMazeIdx1,
      const FlexMazeIdx& dstMazeIdx2,
      const odb::Point& centerPt,
      bool route_with_jumpers);
  // Returns the node to process next and removes it from where it came:
  // the bypassing successor if there is one, otherwise the queue top.
  FlexWavefrontGrid takeNext(std::optional<FlexWavefrontGrid>& bypass);
  // Returns the node that expanding currGrid commits a direction to, and that
  // direction, or -1 while the back trace buffer still reaches the source.
  frMIdx getTailNodeIdx(const FlexWavefrontGrid& currGrid,
                        frDirEnum& tailDir) const;
  // Returns the successor of currGrid in direction dir.
  // nextNode is the node one edge away, (gridX, gridY, gridZ) the node the
  // step ends on, and edgeLength the length of the step's first edge.
  FlexWavefrontGrid expand(FlexWavefrontGrid& currGrid,
                           const Node& currNode,
                           const Node& nextNode,
                           frMIdx gridX,
                           frMIdx gridY,
                           frMIdx gridZ,
                           frCoord edgeLength,
                           frLayer* layer,
                           const frDirEnum& dir,
                           const FlexMazeIdx& dstMazeIdx1,
                           const FlexMazeIdx& dstMazeIdx2,
                           const odb::Point& centerPt,
                           bool route_with_jumpers);
  bool hasAlignedUpDefTrack(
      frLayerNum layerNum,
      const std::map<frLayerNum, frTrackPattern*>& xSubMap,
      const std::map<frLayerNum, frTrackPattern*>& ySubMap) const;

 private:
  bool outOfDieVia(frMIdx x, frMIdx y, frMIdx z, const odb::Rect& dieBox);
  bool hasOutOfDieViol(frMIdx x, frMIdx y, frMIdx z);
  bool isWorkerBorder(frMIdx v, bool isVert);

  friend class FlexDRWorker;
};

}  // namespace drt
