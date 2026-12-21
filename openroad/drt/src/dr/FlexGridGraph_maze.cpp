// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2019-2025, The OpenROAD Authors

#include <algorithm>
#include <atomic>
#include <bitset>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#include "db/drObj/drPin.h"
#include "db/tech/frLayer.h"
#include "dr/FlexDR.h"
#include "dr/FlexGridGraph.h"
#include "dr/FlexMazeTypes.h"
#include "dr/FlexWavefront.h"
#include "dr/WatermarkCost.h"
#include "drt-global.h"
#include "frBaseTypes.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"

using odb::dbTechLayerDir;

namespace drt {
const int debugMazeIter = std::numeric_limits<int>::max();

void FlexGridGraph::printExpansion(const FlexWavefrontGrid& currGrid,
                                   const std::string& keyword)
{
  auto dir = currGrid.getLastDir();
  auto gridX = currGrid.x();
  auto gridY = currGrid.y();
  auto gridZ = currGrid.z();
  dir = (frDirEnum) (OPPOSITEDIR - (int) dir);
  bool gridCost = hasGridCost(gridX, gridY, gridZ, dir);
  bool apCost = hasApCost(gridX, gridY, gridZ, dir);
  bool drcCost = hasRouteShapeCostAdj(gridX, gridY, gridZ, dir, false);
  bool markerCost = hasMarkerCostAdj(gridX, gridY, gridZ, dir);
  bool shapeCost = hasFixedShapeCostAdj(gridX, gridY, gridZ, dir, false);
  bool blockCost = isBlocked(gridX, gridY, gridZ, dir);
  bool guideCost = hasGuide(gridX, gridY, gridZ, dir);
  frCoord edgeLength = getEdgeLength(gridX, gridY, gridZ, dir);
  odb::Point pt;
  getPoint(pt, currGrid.x(), currGrid.y());
  dump_file_ << fmt::format(
      "{} {} pt {} cost {} pathCost {} lastDir {} estCost {} gridX {} gridY "
      "{} ",
      keyword,
      currGrid.z(),
      pt,
      currGrid.getCost(),
      currGrid.getPathCost(),
      currGrid.getLastDir(),
      currGrid.getCost() - currGrid.getPathCost(),
      gridX,
      gridY);
  dump_file_ << fmt::format(
      "gridCost {} apCost {} drcCost {} markerCost {} shapeCost {} blockCost "
      "{} "
      "guideCost {} edgeLength {} ",
      gridCost,
      apCost,
      drcCost,
      markerCost,
      shapeCost,
      blockCost,
      guideCost,
      edgeLength);
  dump_file_ << fmt::format(
      "id {} parent_id {}\n", currGrid.getId(), currGrid.getParentId());
  dump_file_.flush();
}
FlexWavefrontGrid FlexGridGraph::expand(FlexWavefrontGrid& currGrid,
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
                                        bool route_with_jumpers)
{
  FlexMazeIdx nextIdx(gridX, gridY, gridZ);
  // A planar step may cross pass-through nodes: stepLength spans the whole
  // step and lastEdgeLength is the length of its last edge.
  frCoord stepLength = edgeLength;
  frCoord lastEdgeLength = edgeLength;
  if (dir == frDirEnum::E || dir == frDirEnum::W) {
    stepLength = std::abs(xCoords_[gridX] - xCoords_[currGrid.x()]);
    lastEdgeLength = dir == frDirEnum::E
                         ? xCoords_[gridX] - xCoords_[gridX - 1]
                         : xCoords_[gridX + 1] - xCoords_[gridX];
  } else if (dir == frDirEnum::N || dir == frDirEnum::S) {
    stepLength = std::abs(yCoords_[gridY] - yCoords_[currGrid.y()]);
    lastEdgeLength = dir == frDirEnum::N
                         ? yCoords_[gridY] - yCoords_[gridY - 1]
                         : yCoords_[gridY + 1] - yCoords_[gridY];
  }
  // get cost
  const frCost nextEstCost
      = getEstCost(nextIdx, dstMazeIdx1, dstMazeIdx2, dir, lastEdgeLength);
  const frCost nextPathCost = getNextPathCost(currGrid,
                                              currNode,
                                              nextNode,
                                              dir,
                                              nextIdx,
                                              edgeLength,
                                              layer,
                                              route_with_jumpers);
  odb::Point currPt;
  getPoint(currPt, gridX, gridY);
  frCoord currDist = odb::Point::manhattanDistance(currPt, centerPt);

  // vlength calculation
  frCoord currVLengthX = 0;
  frCoord currVLengthY = 0;
  currGrid.getVLength(currVLengthX, currVLengthY);
  auto nextVLengthX = currVLengthX;
  auto nextVLengthY = currVLengthY;
  bool nextIsPrevViaUp = currGrid.isPrevViaUp();
  if (dir == frDirEnum::U || dir == frDirEnum::D) {
    nextVLengthX = 0;
    nextVLengthY = 0;
    nextIsPrevViaUp
        = (dir == frDirEnum::D);  // up via if current path goes down
  } else {
    if (currVLengthX != std::numeric_limits<frCoord>::max()
        && currVLengthY != std::numeric_limits<frCoord>::max()) {
      if (dir == frDirEnum::W || dir == frDirEnum::E) {
        nextVLengthX += stepLength;
      } else {
        nextVLengthY += stepLength;
      }
    }
  }

  // tlength calculation
  auto currTLength = currGrid.getTLength();
  auto nextTLength = currTLength;
  // if there was a turn, then add tlength
  if (currTLength != std::numeric_limits<frCoord>::max()) {
    nextTLength += stepLength;
  }
  // if current is a turn, then reset tlength
  if (currGrid.getLastDir() != frDirEnum::UNKNOWN
      && currGrid.getLastDir() != dir) {
    nextTLength = stepLength;
  }
  // if current is a via, then reset tlength
  if (dir == frDirEnum::U || dir == frDirEnum::D) {
    nextTLength = std::numeric_limits<frCoord>::max();
  }

  FlexWavefrontGrid nextWavefrontGrid(
      gridX,
      gridY,
      gridZ,
      nextVLengthX,
      nextVLengthY,
      nextIsPrevViaUp,
      nextTLength,
      currDist,
      nextPathCost,
      wrong_way_watermark_multiplier_ != 1.0f
          ? addWatermarkCosts(nextPathCost, nextEstCost)
          : nextPathCost + nextEstCost,
      currGrid.getBackTraceBuffer());
  if (dir == frDirEnum::U || dir == frDirEnum::D) {
    nextWavefrontGrid.resetLength();
    if (dir == frDirEnum::U) {
      nextWavefrontGrid.setPrevViaUp(false);
    } else {
      nextWavefrontGrid.setPrevViaUp(true);
    }
  }
  if (currGrid.getSrcTaperBox()
      && currGrid.getSrcTaperBox()->contains(nextWavefrontGrid.x(),
                                             nextWavefrontGrid.y(),
                                             nextWavefrontGrid.z())) {
    nextWavefrontGrid.setSrcTaperBox(currGrid.getSrcTaperBox());
  }
  // update wavefront buffer
  nextWavefrontGrid.shiftAddBuffer(dir);
  if (debug_) {
    nextWavefrontGrid.setId(curr_id_++);
    nextWavefrontGrid.setParentId(currGrid.getId());
    printExpansion(nextWavefrontGrid, "Pushing");
  }
  if (drWorker_->getDRIter() >= debugMazeIter) {
    std::cout << "Creating " << nextWavefrontGrid.x() << " "
              << nextWavefrontGrid.y() << " " << nextWavefrontGrid.z()
              << " coords: " << xCoords_[nextWavefrontGrid.x()] << " "
              << yCoords_[nextWavefrontGrid.y()] << " cost "
              << nextWavefrontGrid.getCost() << " g "
              << nextWavefrontGrid.getPathCost() << "\n";
  }
  return nextWavefrontGrid;
}

frMIdx FlexGridGraph::getTailNodeIdx(const FlexWavefrontGrid& currGrid,
                                     frDirEnum& tailDir) const
{
  FlexWavefrontGrid grid = currGrid;
  // Which direction is added does not matter, only what it pushes out.
  tailDir = grid.shiftAddBuffer(frDirEnum::UNKNOWN);
  if (tailDir == frDirEnum::UNKNOWN) {
    return -1;
  }
  int gridX = currGrid.x();
  int gridY = currGrid.y();
  int gridZ = currGrid.z();
  auto backTraceBuffer = currGrid.getBackTraceBuffer();
  for (int i = 0; i < WAVEFRONTBUFFERSIZE - 1; ++i) {
    getPrevSearchGrid(gridX, gridY, gridZ, getLastDir(backTraceBuffer));
    backTraceBuffer >>= DIRBITSIZE;
  }
  return getIdx(gridX, gridY, gridZ);
}

std::optional<FlexWavefrontGrid> FlexGridGraph::expandWavefront(
    FlexWavefrontGrid& currGrid,
    frMIdx currNodeIdx,
    const FlexMazeIdx& dstMazeIdx1,
    const FlexMazeIdx& dstMazeIdx2,
    const odb::Point& centerPt,
    bool route_with_jumpers)
{
  const frMIdx currX = currGrid.x();
  const frMIdx currY = currGrid.y();
  const frMIdx currZ = currGrid.z();
  const Node& currNode = nodes_[currNodeIdx];
  uint8_t dirs = currNode.adjEdgeMask;
  const frDirEnum lastDir = currGrid.getLastDir();
  if (lastDir != frDirEnum::UNKNOWN) {
    const unsigned int oppBit
        = 1u << (static_cast<unsigned int>(oppositeDir(lastDir)) - 1u);
    dirs = static_cast<uint8_t>(dirs & ~oppBit);
  }
  if (dirs == 0) {
    return std::nullopt;
  }
  // Every successor pushes the same direction out of the back trace buffer,
  // to be stored in the same node. If another path got there first, none of
  // them is of use.
  frDirEnum tailDir;
  const frMIdx tailNodeIdx = getTailNodeIdx(currGrid, tailDir);
  if (tailNodeIdx >= 0 && nodes_[tailNodeIdx].prevDir != 0
      && static_cast<frDirEnum>(nodes_[tailNodeIdx].prevDir) != tailDir) {
    return std::nullopt;
  }

  const bool isHorz = (getZDir(currZ) == dbTechLayerDir::HORIZONTAL);
  frLayer* const layer = getTech()->getLayer(getLayerNum(currZ));
  const bool wideNdr
      = ndr_ != nullptr
        && ndr_->getWidth(currZ) > static_cast<frCoord>(layer->getWidth());
  const frCoord ndrHalfWidth = wideNdr ? ndr_->getWidth(currZ) / 2 : 0;

  // The highest-ranked successor so far; the others are queued.
  std::optional<FlexWavefrontGrid> best;
  while (dirs != 0) {
    const int bit = std::countr_zero(dirs);
    dirs = static_cast<uint8_t>(static_cast<unsigned int>(dirs)
                                & (static_cast<unsigned int>(dirs) - 1u));
    const frDirEnum dir = static_cast<frDirEnum>(bit + 1);

    frMIdx nextX = currX;
    frMIdx nextY = currY;
    frMIdx nextZ = currZ;
    frMIdx nextNodeIdx = currNodeIdx;
    frCoord edgeLength = 0;
    switch (dir) {
      case frDirEnum::D:
        nextZ = currZ - 1;
        nextNodeIdx = getIdx(currX, currY, nextZ);
        edgeLength = zHeights_[currZ] - zHeights_[nextZ];
        break;
      // A neighbor along the layer's line is the adjacent index; one on
      // another line is looked up, since lines are stored apart.
      case frDirEnum::S:
        nextY = currY - 1;
        nextNodeIdx = isHorz ? getIdx(currX, nextY, currZ) : currNodeIdx - 1;
        edgeLength = yCoords_[currY] - yCoords_[nextY];
        break;
      case frDirEnum::W:
        nextX = currX - 1;
        nextNodeIdx = isHorz ? currNodeIdx - 1 : getIdx(nextX, currY, currZ);
        edgeLength = xCoords_[currX] - xCoords_[nextX];
        break;
      case frDirEnum::E:
        nextX = currX + 1;
        nextNodeIdx = isHorz ? currNodeIdx + 1 : getIdx(nextX, currY, currZ);
        edgeLength = xCoords_[nextX] - xCoords_[currX];
        break;
      case frDirEnum::N:
        nextY = currY + 1;
        nextNodeIdx = isHorz ? getIdx(currX, nextY, currZ) : currNodeIdx + 1;
        edgeLength = yCoords_[nextY] - yCoords_[currY];
        break;
      case frDirEnum::U:
        nextZ = currZ + 1;
        nextNodeIdx = getIdx(currX, currY, nextZ);
        edgeLength = zHeights_[nextZ] - zHeights_[currZ];
        break;
      default:
        continue;
    }

    const Node& nextNode = nodes_[nextNodeIdx];
    // A planar step crosses pass-through nodes up to the next search stop.
    frMIdx stopX = nextX;
    frMIdx stopY = nextY;
    const Node* stopNode = &nextNode;
    if (!isSearchStop(nextNode)) {
      getNextSearchGrid(stopX, stopY, nextZ, dir);
      stopNode = &nodes_[getIdx(stopX, stopY, nextZ)];
    }
    if (stopNode->isSrc || stopNode->prevDir != 0) {
      continue;
    }
    // A step that crosses pass-through nodes leaves a source on the same
    // track, so it gets the same check as a step from a non-source node.
    const bool crossed = stopNode != &nextNode;
    if (wideNdr && (crossed || !currNode.isSrc)) {
      if ((dir == frDirEnum::N || dir == frDirEnum::S)
          && (xCoords_[currX] - ndrHalfWidth < dieBox_.xMin()
              || xCoords_[currX] + ndrHalfWidth > dieBox_.xMax())) {
        continue;
      }
      if ((dir == frDirEnum::E || dir == frDirEnum::W)
          && (yCoords_[currY] - ndrHalfWidth < dieBox_.yMin()
              || yCoords_[currY] + ndrHalfWidth > dieBox_.yMax())) {
        continue;
      }
    }

    if (tailNodeIdx >= 0 && nodes_[tailNodeIdx].prevDir == 0) {
      nodes_[tailNodeIdx].prevDir = static_cast<uint8_t>(tailDir);
      dirtyPrevDirs_.push_back(tailNodeIdx);
    }
    const FlexWavefrontGrid next = expand(currGrid,
                                          currNode,
                                          nextNode,
                                          stopX,
                                          stopY,
                                          nextZ,
                                          edgeLength,
                                          layer,
                                          dir,
                                          dstMazeIdx1,
                                          dstMazeIdx2,
                                          centerPt,
                                          route_with_jumpers);
    if (best && next < *best) {
      wavefront_.push(next);
    } else {
      if (best) {
        wavefront_.push(*best);
      }
      best = next;
    }
  }
  // Queuing the best successor would only have it popped next when it
  // outranks the queue top. On a tie it is queued, so the queue decides.
  if (best && !wavefront_.empty() && !(wavefront_.top() < *best)) {
    wavefront_.push(*best);
    best.reset();
  }
  return best;
}

frCost FlexGridGraph::getEstCost(const FlexMazeIdx& next,
                                 const FlexMazeIdx& dstMazeIdx1,
                                 const FlexMazeIdx& dstMazeIdx2,
                                 const frDirEnum& dir,
                                 frCoord edgeLength) const
{
  const int gridX = next.x();
  const int gridY = next.y();
  const int gridZ = next.z();
  // bend cost
  int bendCnt = 0;
  int forbiddenPenalty = 0;
  odb::Point srcPoint, dstPoint1, dstPoint2;
  getPoint(srcPoint, gridX, gridY);
  getPoint(dstPoint1, dstMazeIdx1.x(), dstMazeIdx1.y());
  getPoint(dstPoint2, dstMazeIdx2.x(), dstMazeIdx2.y());
  frCoord minCostX = std::max(
      {dstPoint1.x() - srcPoint.x(), srcPoint.x() - dstPoint2.x(), 0});
  frCoord minCostY = std::max(
      {dstPoint1.y() - srcPoint.y(), srcPoint.y() - dstPoint2.y(), 0});
  frCoord minCostZ = std::max({getZHeight(dstMazeIdx1.z()) - getZHeight(gridZ),
                               getZHeight(gridZ) - getZHeight(dstMazeIdx2.z()),
                               0});

  bendCnt += (minCostX && dir != frDirEnum::UNKNOWN && dir != frDirEnum::E
              && dir != frDirEnum::W)
                 ? 1
                 : 0;
  bendCnt += (minCostY && dir != frDirEnum::UNKNOWN && dir != frDirEnum::S
              && dir != frDirEnum::N)
                 ? 1
                 : 0;
  bendCnt += (minCostZ && dir != frDirEnum::UNKNOWN && dir != frDirEnum::U
              && dir != frDirEnum::D)
                 ? 1
                 : 0;

  // If we are on the destination layer we will have to wrong way jog or
  // via up/down or down/up so add the cheapest of those to the estimate
  if (gridZ == dstMazeIdx1.z() && dstMazeIdx1.z() == dstMazeIdx2.z()) {
  }

  const bool isForbidden = isForbiddenNearDst(next, dstMazeIdx1, dstMazeIdx2);
  if (isForbidden) {
    if (drWorker_->getDRIter() >= 3) {
      forbiddenPenalty = 2 * ggMarkerCost_ * edgeLength;
    } else {
      forbiddenPenalty = 2 * ggDRCCost_ * edgeLength;
    }
  }
  return (minCostX + minCostY + minCostZ + bendCnt + forbiddenPenalty);
}

bool FlexGridGraph::isForbiddenNearDst(const FlexMazeIdx& next,
                                       const FlexMazeIdx& dstMazeIdx1,
                                       const FlexMazeIdx& dstMazeIdx2) const
{
  const int gridX = next.x();
  const int gridY = next.y();
  const int gridZ = next.z();
  odb::Point dstPoint1;
  getPoint(dstPoint1, dstMazeIdx1.x(), dstMazeIdx1.y());
  odb::Point nextPoint;
  getPoint(nextPoint, gridX, gridY);
  // avoid propagating to location that will cause forbidden via spacing to
  // boundary pin
  if (dstMazeIdx1.z() == dstMazeIdx2.z() && gridZ == dstMazeIdx1.z()) {
    auto layerNum = (gridZ + 1) * 2;
    auto layer = getTech()->getLayer(layerNum);
    if (!router_cfg_->USENONPREFTRACKS || layer->isUnidirectional()) {
      bool isH = layer->isHorizontal();
      if (isH && dstMazeIdx1.y() == dstMazeIdx2.y()) {
        auto gap = abs(nextPoint.y() - dstPoint1.y());
        if (gap
            && (layerNum - 2 < router_cfg_->BOTTOM_ROUTING_LAYER
                || getTech()->isVia2ViaForbiddenLen(
                    gridZ - 1, false, false, false, gap, ndr_))
            && (layerNum + 2 > getTech()->getTopLayerNum()
                || getTech()->isVia2ViaForbiddenLen(
                    gridZ + 1, true, true, false, gap, ndr_))) {
          return true;
        }
      } else if (!isH && dstMazeIdx1.x() == dstMazeIdx2.x()) {
        auto gap = abs(nextPoint.x() - dstPoint1.x());
        if (gap
            && (layerNum - 2 < router_cfg_->BOTTOM_ROUTING_LAYER
                || getTech()->isVia2ViaForbiddenLen(
                    gridZ - 1, false, false, true, gap, ndr_))
            && (layerNum + 2 > getTech()->getTopLayerNum()
                || getTech()->isVia2ViaForbiddenLen(
                    gridZ + 1, true, true, true, gap, ndr_))) {
          return true;
        }
      }
    }
  }
  return false;
}

frDirEnum FlexGridGraph::getLastDir(const BackTraceBuffer buffer) const
{
  return static_cast<frDirEnum>(buffer & 0b111u);
}

void FlexGridGraph::getNextGrid(frMIdx& gridX,
                                frMIdx& gridY,
                                frMIdx& gridZ,
                                const frDirEnum dir) const
{
  gridX += (dir == frDirEnum::E) - (dir == frDirEnum::W);
  gridY += (dir == frDirEnum::N) - (dir == frDirEnum::S);
  gridZ += (dir == frDirEnum::U) - (dir == frDirEnum::D);
}

void FlexGridGraph::getPrevGrid(frMIdx& gridX,
                                frMIdx& gridY,
                                frMIdx& gridZ,
                                const frDirEnum dir) const
{
  gridX -= (dir == frDirEnum::E) - (dir == frDirEnum::W);
  gridY -= (dir == frDirEnum::N) - (dir == frDirEnum::S);
  gridZ -= (dir == frDirEnum::U) - (dir == frDirEnum::D);
}

void FlexGridGraph::getNextSearchGrid(frMIdx& gridX,
                                      frMIdx& gridY,
                                      frMIdx& gridZ,
                                      const frDirEnum dir) const
{
  getNextGrid(gridX, gridY, gridZ, dir);
  if (dir == frDirEnum::U || dir == frDirEnum::D || dir == frDirEnum::UNKNOWN) {
    return;
  }
  while (!isSearchStop(gridX, gridY, gridZ)) {
    getNextGrid(gridX, gridY, gridZ, dir);
  }
}

void FlexGridGraph::getPrevSearchGrid(frMIdx& gridX,
                                      frMIdx& gridY,
                                      frMIdx& gridZ,
                                      const frDirEnum dir) const
{
  getPrevGrid(gridX, gridY, gridZ, dir);
  if (dir == frDirEnum::U || dir == frDirEnum::D || dir == frDirEnum::UNKNOWN) {
    return;
  }
  while (!isSearchStop(gridX, gridY, gridZ)) {
    getPrevGrid(gridX, gridY, gridZ, dir);
  }
}

frCost FlexGridGraph::getNextPathCost(const FlexWavefrontGrid& currGrid,
                                      const Node& currNode,
                                      const Node& nextNode,
                                      const frDirEnum& dir,
                                      const FlexMazeIdx& stop,
                                      frCoord edgeLength,
                                      frLayer* layer,
                                      bool route_with_jumpers) const
{
  // One test per expansion decides which arithmetic the whole step uses.
  if (wrong_way_watermark_multiplier_ != 1.0f) {
    return getNextPathCostImpl<true>(currGrid,
                                     currNode,
                                     nextNode,
                                     dir,
                                     stop,
                                     edgeLength,
                                     layer,
                                     route_with_jumpers);
  }
  return getNextPathCostImpl<false>(currGrid,
                                    currNode,
                                    nextNode,
                                    dir,
                                    stop,
                                    edgeLength,
                                    layer,
                                    route_with_jumpers);
}

template <bool kWatermark>
frCost FlexGridGraph::getNextPathCostImpl(const FlexWavefrontGrid& currGrid,
                                          const Node& currNode,
                                          const Node& nextNode,
                                          const frDirEnum& dir,
                                          const FlexMazeIdx& stop,
                                          frCoord edgeLength,
                                          frLayer* layer,
                                          bool route_with_jumpers) const
{
  // The ordinary path keeps the router's 32-bit unsigned arithmetic exactly;
  // the watermark path widens so a saturated edge cannot wrap the total.
  using Cost = std::conditional_t<kWatermark, uint64_t, frCost>;
  frMIdx gridZ = currGrid.z();
  Cost nextPathCost = currGrid.getPathCost();
  // bending cost
  auto currDir = currGrid.getLastDir();

  if (currDir != dir && currDir != frDirEnum::UNKNOWN) {
    // original
    ++nextPathCost;
  }

  // via2viaForbiddenLen enablement
  if (dir == frDirEnum::U || dir == frDirEnum::D) {
    frCoord currVLengthX = 0;
    frCoord currVLengthY = 0;
    currGrid.getVLength(currVLengthX, currVLengthY);
    bool isCurrViaUp = (dir == frDirEnum::U);
    bool isForbiddenVia2Via = false;
    // check only y
    if (currVLengthX == 0 && currVLengthY > 0) {
      isForbiddenVia2Via
          = getTech()->isVia2ViaForbiddenLen(gridZ,
                                             !(currGrid.isPrevViaUp()),
                                             !isCurrViaUp,
                                             false,
                                             currVLengthY,
                                             ndr_);
      // check only x
    } else if (currVLengthX > 0 && currVLengthY == 0) {
      isForbiddenVia2Via
          = getTech()->isVia2ViaForbiddenLen(gridZ,
                                             !(currGrid.isPrevViaUp()),
                                             !isCurrViaUp,
                                             true,
                                             currVLengthX,
                                             ndr_);
      // check both x and y
    } else {
      if (getTech()->isVia2ViaPRL(gridZ,
                                  !(currGrid.isPrevViaUp()),
                                  !isCurrViaUp,
                                  false,
                                  currVLengthY)
          || getTech()->isVia2ViaPRL(gridZ,
                                     !(currGrid.isPrevViaUp()),
                                     !isCurrViaUp,
                                     true,
                                     currVLengthX)) {
        isForbiddenVia2Via
            = getTech()->isVia2ViaForbiddenLen(gridZ,
                                               !(currGrid.isPrevViaUp()),
                                               !isCurrViaUp,
                                               false,
                                               currVLengthY,
                                               ndr_)
              || getTech()->isVia2ViaForbiddenLen(gridZ,
                                                  !(currGrid.isPrevViaUp()),
                                                  !isCurrViaUp,
                                                  true,
                                                  currVLengthX,
                                                  ndr_);
      } else {
        isForbiddenVia2Via
            = getTech()->isVia2ViaForbiddenLen(gridZ,
                                               !(currGrid.isPrevViaUp()),
                                               !isCurrViaUp,
                                               false,
                                               currVLengthY,
                                               ndr_)
              && getTech()->isVia2ViaForbiddenLen(gridZ,
                                                  !(currGrid.isPrevViaUp()),
                                                  !isCurrViaUp,
                                                  true,
                                                  currVLengthX,
                                                  ndr_);
      }
    }

    if (isForbiddenVia2Via) {
      if (drWorker_) {
        if (drWorker_->getDRIter() >= debugMazeIter) {
          std::cout << "isForbiddenVia2Via\n";
        }
        if (drWorker_->getDRIter() >= 3) {
          nextPathCost += Cost{2} * ggMarkerCost_ * edgeLength;
        } else {
          nextPathCost += Cost{2} * ggDRCCost_ * edgeLength;
        }
      }
    }
  }

  // via2turn forbidden len enablement
  frCoord tLength = std::numeric_limits<frCoord>::max();
  frCoord tLengthDummy = 0;
  bool isTLengthViaUp = false;
  bool isForbiddenTLen = false;
  if (currDir != frDirEnum::UNKNOWN && currDir != dir) {
    // next dir is a via
    if (dir == frDirEnum::U || dir == frDirEnum::D) {
      isTLengthViaUp = (dir == frDirEnum::U);
      // if there was a turn before
      if (currDir == frDirEnum::W || currDir == frDirEnum::E) {
        tLength = currGrid.getTLength();
        if (getTech()->isViaForbiddenTurnLen(
                gridZ, !isTLengthViaUp, true, tLength, ndr_)) {
          isForbiddenTLen = true;
        }
      } else if (currDir == frDirEnum::S || currDir == frDirEnum::N) {
        tLength = currGrid.getTLength();
        if (getTech()->isViaForbiddenTurnLen(
                gridZ, !isTLengthViaUp, false, tLength, ndr_)) {
          isForbiddenTLen = true;
        }
      }
      // curr is a planar turn
    } else {
      isTLengthViaUp = currGrid.isPrevViaUp();
      if (currDir == frDirEnum::W || currDir == frDirEnum::E) {
        currGrid.getVLength(tLength, tLengthDummy);
        if (getTech()->isViaForbiddenTurnLen(
                gridZ, !isTLengthViaUp, true, tLength, ndr_)) {
          isForbiddenTLen = true;
        }
      } else if (currDir == frDirEnum::S || currDir == frDirEnum::N) {
        currGrid.getVLength(tLengthDummy, tLength);
        if (getTech()->isViaForbiddenTurnLen(
                gridZ, !isTLengthViaUp, false, tLength, ndr_)) {
          isForbiddenTLen = true;
        }
      }
    }
    if (isForbiddenTLen) {
      if (drWorker_) {
        if (drWorker_->getDRIter() >= debugMazeIter) {
          std::cout << "isForbiddenTLen\n";
        }
        if (drWorker_->getDRIter() >= 3) {
          nextPathCost += Cost{2} * ggDRCCost_ * edgeLength;
        } else {
          nextPathCost += Cost{2} * ggMarkerCost_ * edgeLength;
        }
      }
    }
  }
  nextPathCost += getNodeEdgeCost<kWatermark>(currNode,
                                              nextNode,
                                              dir,
                                              gridZ,
                                              edgeLength,
                                              layer,
                                              useNDRCosts(currGrid),
                                              route_with_jumpers);
  if (dir != frDirEnum::U && dir != frDirEnum::D) {
    addPassThroughCosts<kWatermark>(
        nextPathCost, currGrid, dir, stop, layer, route_with_jumpers);
  }

  if constexpr (kWatermark) {
    // A saturated watermark edge must not wrap when added to the path.
    return saturateWatermarkCost(nextPathCost);
  } else {
    return nextPathCost;
  }
}

template <bool kWatermark>
void FlexGridGraph::addPassThroughCosts(
    std::conditional_t<kWatermark, uint64_t, frCost>& pathCost,
    const FlexWavefrontGrid& currGrid,
    const frDirEnum dir,
    const FlexMazeIdx& stop,
    frLayer* layer,
    const bool route_with_jumpers) const
{
  const frBox3D* src_taper = currGrid.getSrcTaperBox();
  frMIdx x = currGrid.x();
  frMIdx y = currGrid.y();
  frMIdx z = currGrid.z();
  getNextGrid(x, y, z, dir);
  while (x != stop.x() || y != stop.y()) {
    const Node& node = nodes_[getIdx(x, y, z)];
    const bool use_ndr = ndr_ != nullptr
                         && !(src_taper && src_taper->contains(x, y, z))
                         && !(dstTaperBox_ && dstTaperBox_->contains(x, y, z));
    const frMIdx prev_x = x;
    const frMIdx prev_y = y;
    getNextGrid(x, y, z, dir);
    const frCoord length = std::abs(xCoords_[x] - xCoords_[prev_x])
                           + std::abs(yCoords_[y] - yCoords_[prev_y]);
    if constexpr (kWatermark) {
      pathCost = saturateWatermarkCost(pathCost);
    }
    pathCost += getNodeEdgeCost<kWatermark>(node,
                                            nodes_[getIdx(x, y, z)],
                                            dir,
                                            z,
                                            length,
                                            layer,
                                            use_ndr,
                                            route_with_jumpers);
  }
}

template <bool kWatermark>
frCost FlexGridGraph::getNodeEdgeCost(const Node& currNode,
                                      const Node& nextNode,
                                      frDirEnum dir,
                                      frMIdx gridZ,
                                      frCoord edgeLength,
                                      frLayer* layer,
                                      bool considerNDR,
                                      bool route_with_jumpers) const
{
  const Node& edgeNode
      = (dir == frDirEnum::E || dir == frDirEnum::N || dir == frDirEnum::U)
            ? currNode
            : nextNode;
  bool gridCost = false;
  bool blockCost = false;
  bool drcCost = false;
  bool markerCost = false;
  bool shapeCost = false;
  if (dir == frDirEnum::E || dir == frDirEnum::W) {
    gridCost = edgeNode.hasEdgeCostEast != 0;
    blockCost = edgeNode.isBlockedEast != 0;
    drcCost = considerNDR ? (nextNode.routeShapeCostPlanar
                             | nextNode.routeShapeCostPlanarNDR)
                                != 0
                          : nextNode.routeShapeCostPlanar != 0;
    markerCost = nextNode.markerCostPlanar != 0;
    shapeCost = considerNDR ? (nextNode.fixedShapeCostPlanarHorz
                               | nextNode.fixedShapeCostPlanarHorzNDR)
                                  != 0
                            : nextNode.fixedShapeCostPlanarHorz != 0;
  } else if (dir == frDirEnum::N || dir == frDirEnum::S) {
    gridCost = edgeNode.hasEdgeCostNorth != 0;
    blockCost = edgeNode.isBlockedNorth != 0;
    drcCost = considerNDR ? (nextNode.routeShapeCostPlanar
                             | nextNode.routeShapeCostPlanarNDR)
                                != 0
                          : nextNode.routeShapeCostPlanar != 0;
    markerCost = nextNode.markerCostPlanar != 0;
    shapeCost = considerNDR ? (nextNode.fixedShapeCostPlanarVert
                               | nextNode.fixedShapeCostPlanarVertNDR)
                                  != 0
                            : nextNode.fixedShapeCostPlanarVert != 0;
  } else {
    gridCost = edgeNode.hasEdgeCostUp != 0;
    blockCost = edgeNode.isBlockedUp != 0;
    drcCost = considerNDR
                  ? (edgeNode.routeShapeCostVia | edgeNode.routeShapeCostViaNDR)
                        != 0
                  : edgeNode.routeShapeCostVia != 0;
    markerCost = edgeNode.markerCostVia != 0;
    if (considerNDR) {
      shapeCost
          = (edgeNode.fixedShapeCostVia | edgeNode.fixedShapeCostViaNDR) != 0;
    } else {
      shapeCost = edgeNode.fixedShapeCostVia != 0;
    }
  }
  const bool guideCost = nodeHasGuide(nextNode);
  const frUInt4 jumper_cost = route_with_jumpers ? 10 : 1;

  if constexpr (!kWatermark) {
    return edgeLength + (gridCost ? router_cfg_->GRIDCOST * edgeLength : 0)
           + (drcCost ? ggDRCCost_ * edgeLength : 0)
           + (markerCost ? ggMarkerCost_ * edgeLength : 0)
           + (shapeCost ? ggFixedShapeCost_ * edgeLength : 0)
           + (blockCost ? router_cfg_->BLOCKCOST * layer->getMinWidth() * 20
                        : 0)
           + (!guideCost ? (router_cfg_->GUIDECOST * jumper_cost) * edgeLength
                         : 0);
  } else {
    uint64_t gridCostVal
        = gridCost ? uint64_t{router_cfg_->GRIDCOST} * edgeLength : 0;
    if (isWrongWayEdge(gridZ, dir)) {
      gridCostVal
          = scaledWatermarkCost(uint64_t{router_cfg_->GRIDCOST} * edgeLength,
                                wrong_way_watermark_multiplier_);
    }
    const uint64_t cost
        = static_cast<uint64_t>(edgeLength) + gridCostVal
          + (drcCost ? uint64_t{ggDRCCost_} * edgeLength : 0)
          + (markerCost ? uint64_t{ggMarkerCost_} * edgeLength : 0)
          + (shapeCost ? uint64_t{ggFixedShapeCost_} * edgeLength : 0)
          + (blockCost
                 ? uint64_t{router_cfg_->BLOCKCOST} * layer->getMinWidth() * 20
                 : 0)
          + (!guideCost
                 ? uint64_t{router_cfg_->GUIDECOST} * jumper_cost * edgeLength
                 : 0);
    return saturateWatermarkCost(cost);
  }
}

frCost FlexGridGraph::getCosts(frMIdx gridX,
                               frMIdx gridY,
                               frMIdx gridZ,
                               frDirEnum dir,
                               frLayer* layer,
                               bool considerNDR,
                               bool route_with_jumpers) const
{
  const frMIdx currIdx = getIdx(gridX, gridY, gridZ);
  frMIdx nextX = gridX;
  frMIdx nextY = gridY;
  frMIdx nextZ = gridZ;
  getNextGrid(nextX, nextY, nextZ, dir);
  const frMIdx nextIdx = getIdx(nextX, nextY, nextZ);
  const frCoord edgeLength = getEdgeLength(gridX, gridY, gridZ, dir);
  if (wrong_way_watermark_multiplier_ != 1.0f) {
    return getNodeEdgeCost<true>(nodes_[currIdx],
                                 nodes_[nextIdx],
                                 dir,
                                 gridZ,
                                 edgeLength,
                                 layer,
                                 considerNDR,
                                 route_with_jumpers);
  }
  return getNodeEdgeCost<false>(nodes_[currIdx],
                                nodes_[nextIdx],
                                dir,
                                gridZ,
                                edgeLength,
                                layer,
                                considerNDR,
                                route_with_jumpers);
}

bool FlexGridGraph::useNDRCosts(const FlexWavefrontGrid& p) const
{
  if (ndr_) {
    if (p.getSrcTaperBox()
        && p.getSrcTaperBox()->contains(p.x(), p.y(), p.z())) {
      return false;
    }
    if (dstTaperBox_ && dstTaperBox_->contains(p.x(), p.y(), p.z())) {
      return false;
    }
    return true;
  }
  return false;
}

frMIdx FlexGridGraph::getLowerBoundIndex(const frVector<frCoord>& tracks,
                                         frCoord v) const
{
  return std::ranges::lower_bound(tracks, v) - tracks.begin();
}

frMIdx FlexGridGraph::getUpperBoundIndex(const frVector<frCoord>& tracks,
                                         frCoord v) const
{
  auto it = std::ranges::upper_bound(tracks, v);
  if (it == tracks.end()) {
    it = std::prev(it);
  }
  return it - tracks.begin();
}

void FlexGridGraph::traceBackPath(const FlexWavefrontGrid& currGrid,
                                  std::vector<FlexMazeIdx>& path,
                                  std::vector<FlexMazeIdx>& root,
                                  FlexMazeIdx& ccMazeIdx1,
                                  FlexMazeIdx& ccMazeIdx2) const
{
  frDirEnum prevDir = frDirEnum::UNKNOWN, currDir = frDirEnum::UNKNOWN;
  int currX = currGrid.x(), currY = currGrid.y(), currZ = currGrid.z();
  // pop content in buffer
  auto backTraceBuffer = currGrid.getBackTraceBuffer();
  for (int i = 0; i < WAVEFRONTBUFFERSIZE; ++i) {
    // current grid is src
    if (isSrc(currX, currY, currZ)) {
      break;
    }
    // get last direction
    currDir = getLastDir(backTraceBuffer);
    backTraceBuffer >>= DIRBITSIZE;
    if (currDir == frDirEnum::UNKNOWN) {
      std::cout << "Warning: unexpected direction in tracBackPath\n";
      break;
    }
    root.emplace_back(currX, currY, currZ);
    // push point to path
    if (currDir != prevDir) {
      path.emplace_back(currX, currY, currZ);
    }
    getPrevSearchGrid(currX, currY, currZ, currDir);
    prevDir = currDir;
  }
  // trace back according to grid prev dir
  while (!isSrc(currX, currY, currZ)) {
    // get last direction
    currDir = getPrevAstarNodeDir({currX, currY, currZ});
    root.emplace_back(currX, currY, currZ);
    if (currDir == frDirEnum::UNKNOWN) {
      std::cout << "Warning: unexpected direction in tracBackPath\n";
      break;
    }
    if (currDir != prevDir) {
      path.emplace_back(currX, currY, currZ);
    }
    getPrevSearchGrid(currX, currY, currZ, currDir);
    prevDir = currDir;
  }
  // add final path to src, only add when path exists; no path exists (src =
  // dst)
  if (!path.empty()) {
    path.emplace_back(currX, currY, currZ);
  }
  for (auto& mi : path) {
    ccMazeIdx1.set(std::min(ccMazeIdx1.x(), mi.x()),
                   std::min(ccMazeIdx1.y(), mi.y()),
                   std::min(ccMazeIdx1.z(), mi.z()));
    ccMazeIdx2.set(std::max(ccMazeIdx2.x(), mi.x()),
                   std::max(ccMazeIdx2.y(), mi.y()),
                   std::max(ccMazeIdx2.z(), mi.z()));
  }
}

FlexWavefrontGrid FlexGridGraph::takeNext(
    std::optional<FlexWavefrontGrid>& bypass)
{
  if (bypass) {
    const FlexWavefrontGrid next = *bypass;
    bypass.reset();
    return next;
  }
  const FlexWavefrontGrid next = wavefront_.top();
  wavefront_.pop();
  return next;
}

void FlexGridGraph::initCompactSearch(CompactSearch& search,
                                      const FlexMazeIdx& dst_idx1,
                                      const FlexMazeIdx& dst_idx2,
                                      const odb::Point& center_pt,
                                      const bool route_with_jumpers) const
{
  odb::Point dst_pt1, dst_pt2;
  getPoint(dst_pt1, dst_idx1.x(), dst_idx1.y());
  getPoint(dst_pt2, dst_idx2.x(), dst_idx2.y());
  search.est_x.resize(xCoords_.size());
  search.dist_x.resize(xCoords_.size());
  for (frMIdx x = node_x_lo_; x <= node_x_hi_; ++x) {
    const frCoord coord = xCoords_[x];
    search.est_x[x] = std::max({dst_pt1.x() - coord, coord - dst_pt2.x(), 0});
    search.dist_x[x] = std::abs(coord - center_pt.x());
  }
  search.est_y.resize(yCoords_.size());
  search.dist_y.resize(yCoords_.size());
  for (frMIdx y = node_y_lo_; y <= node_y_hi_; ++y) {
    const frCoord coord = yCoords_[y];
    search.est_y[y] = std::max({dst_pt1.y() - coord, coord - dst_pt2.y(), 0});
    search.dist_y[y] = std::abs(coord - center_pt.y());
  }

  const frMIdx num_layers = zCoords_.size();
  search.layers.resize(num_layers);
  for (frMIdx z = 0; z < num_layers; ++z) {
    CompactSearch::Layer& info = search.layers[z];
    const frLayer* layer = getTech()->getLayer(getLayerNum(z));
    info.line_start = line_start_.data() + line_base_[z];
    info.is_horz = getZDir(z) == dbTechLayerDir::HORIZONTAL;
    info.no_via2via = !getTech()->hasVia2ViaForbiddenLen(z, ndr_);
    info.no_via_turn = !getTech()->hasViaForbiddenTurnLen(z, ndr_);
    info.block_cost = router_cfg_->BLOCKCOST * layer->getMinWidth() * 20;
    info.est_z = std::max({getZHeight(dst_idx1.z()) - getZHeight(z),
                           getZHeight(z) - getZHeight(dst_idx2.z()),
                           0});
    const bool wide_ndr
        = ndr_ != nullptr
          && ndr_->getWidth(z) > static_cast<frCoord>(layer->getWidth());
    info.ndr_half_width = wide_ndr ? ndr_->getWidth(z) / 2 : 0;
  }

  // Whether a place is forbidden depends only on its line on that layer.
  search.forbidden_layer = -1;
  if (dst_idx1.z() == dst_idx2.z()) {
    const frMIdx z = dst_idx1.z();
    const bool is_horz = getTech()->getLayer((z + 1) * 2)->isHorizontal();
    const frMIdx lo = is_horz ? node_y_lo_ : node_x_lo_;
    const frMIdx hi = is_horz ? node_y_hi_ : node_x_hi_;
    search.forbidden_is_horz = is_horz;
    search.forbidden_lines.assign(hi + 1, 0);
    for (frMIdx line = lo; line <= hi; ++line) {
      const FlexMazeIdx idx(
          is_horz ? node_x_lo_ : line, is_horz ? line : node_y_lo_, z);
      if (isForbiddenNearDst(idx, dst_idx1, dst_idx2)) {
        search.forbidden_lines[line] = 1;
        search.forbidden_layer = z;
      }
    }
  }

  const frCost guide_cost
      = router_cfg_->GUIDECOST * (route_with_jumpers ? 10 : 1);
  for (unsigned int i = 0; i < search.unit_cost.size(); ++i) {
    search.unit_cost[i]
        = 1 + ((i & 1) ? router_cfg_->GRIDCOST : 0) + ((i & 2) ? ggDRCCost_ : 0)
          + ((i & 4) ? ggMarkerCost_ : 0) + ((i & 8) ? ggFixedShapeCost_ : 0)
          + ((i & 16) ? guide_cost : 0);
  }
  const bool late = drWorker_->getDRIter() >= 3;
  search.via2via_cost = 2 * (late ? ggMarkerCost_ : ggDRCCost_);
  search.turn_cost = 2 * (late ? ggDRCCost_ : ggMarkerCost_);
}

template <bool kNdr>
uint32_t FlexGridGraph::expandCompact(CompactWavefront& wavefront,
                                      const CompactSearch& search,
                                      const uint32_t slot)
{
  constexpr uint32_t kNone = CompactWavefront::kNone;
  constexpr frCoord kMaxCoord = std::numeric_limits<frCoord>::max();
  static_assert(WAVEFRONTBUFFERSIZE == 2);

  const CompactWavefront::Entry& curr = wavefront.entry(slot);
  Node* const nodes = nodes_.data();
  const Node curr_node = nodes[curr.node];
  unsigned int dirs = curr_node.adjEdgeMask;
  const int last_dir = curr.buffer & 0b111;
  if (last_dir != 0) {
    dirs &= ~(1u << (6 - last_dir));  // not back
  }
  if (dirs == 0) {
    return kNone;
  }
  // Every successor pushes the same direction out of the back trace buffer,
  // to be stored in the parent. If another path got there first, none of
  // them is of use.
  const unsigned int tail_dir = curr.buffer >> DIRBITSIZE;
  const frMIdx tail_node = tail_dir != 0 ? curr.parent : -1;
  if (tail_node >= 0 && nodes[tail_node].prevDir != 0
      && nodes[tail_node].prevDir != tail_dir) {
    return kNone;
  }
  bool commit_tail = tail_node >= 0 && nodes[tail_node].prevDir == 0;

  const frMIdx curr_x = curr.x;
  const frMIdx curr_y = curr.y;
  const frMIdx curr_z = curr.z;
  const frCoord* const x_coords = xCoords_.data();
  const frCoord* const y_coords = yCoords_.data();
  const frCost* const est_x = search.est_x.data();
  const frCost* const est_y = search.est_y.data();
  const CompactSearch::Layer& layer = search.layers.data()[curr_z];
  const bool last_is_planar = last_dir != 0
                              && last_dir != static_cast<int>(frDirEnum::U)
                              && last_dir != static_cast<int>(frDirEnum::D);
  const bool last_is_x = last_dir == static_cast<int>(frDirEnum::W)
                         || last_dir == static_cast<int>(frDirEnum::E);
  const frBox3D* const src_taper
      = kNdr && curr.taper != 0 ? search.taper_boxes[curr.taper - 1] : nullptr;
  const auto use_ndr_costs = [&](frMIdx x, frMIdx y, frMIdx z) {
    return kNdr && !(src_taper && src_taper->contains(x, y, z))
           && !(dstTaperBox_ && dstTaperBox_->contains(x, y, z));
  };
  const bool use_ndr = use_ndr_costs(curr_x, curr_y, curr_z);
  const auto get_index
      = [this](const CompactSearch::Layer& on, frMIdx x, frMIdx y) {
          return on.is_horz ? on.line_start[y - node_y_lo_] + (x - node_x_lo_)
                            : on.line_start[x - node_x_lo_] + (y - node_y_lo_);
        };
  const auto planar_cost = [&](const Node from,
                               const Node to,
                               const bool forward,
                               const bool is_x,
                               const bool ndr,
                               const frCoord length) {
    const Node edge = forward ? from : to;
    const bool grid = is_x ? edge.hasEdgeCostEast : edge.hasEdgeCostNorth;
    const bool blocked = is_x ? edge.isBlockedEast : edge.isBlockedNorth;
    bool shape = to.routeShapeCostPlanar;
    bool fixed
        = is_x ? to.fixedShapeCostPlanarHorz : to.fixedShapeCostPlanarVert;
    if (kNdr && ndr) {
      shape |= to.routeShapeCostPlanarNDR;
      fixed |= is_x ? to.fixedShapeCostPlanarHorzNDR
                    : to.fixedShapeCostPlanarVertNDR;
    }
    const unsigned int kind
        = static_cast<unsigned int>(grid)
          | static_cast<unsigned int>(shape) << 1
          | static_cast<unsigned int>(to.markerCostPlanar) << 2
          | static_cast<unsigned int>(fixed) << 3
          | static_cast<unsigned int>(!nodeHasGuide(to)) << 4;
    return length * search.unit_cost.data()[kind]
           + (blocked ? layer.block_cost : 0);
  };

  // The highest-ranked successor so far; the others are queued.
  uint32_t best = kNone;
  uint64_t best_rank = 0;
  for (; dirs != 0; dirs &= dirs - 1) {
    const int bit = std::countr_zero(dirs);
    const frDirEnum dir = static_cast<frDirEnum>(bit + 1);
    const bool is_turn = last_dir != 0 && last_dir != bit + 1;
    frMIdx x = curr_x;
    frMIdx y = curr_y;
    frMIdx z = curr_z;
    frMIdx node_idx;
    frCoord last_length;  // of the step's last edge
    frCost path_cost = curr.path_cost + (is_turn ? 1 : 0);
    frCost cost;
    frCoord v_length_x;
    frCoord v_length_y;
    frCoord t_length;
    bool prev_via_up;
    if (dir == frDirEnum::U || dir == frDirEnum::D) {
      const bool up = dir == frDirEnum::U;
      z += up ? 1 : -1;
      node_idx = get_index(search.layers.data()[z], x, y);
      const Node node = nodes[node_idx];
      if (node.isSrc || node.prevDir != 0) {
        continue;
      }
      const Node edge = up ? curr_node : node;
      const frCoord length = up ? zHeights_[z] - zHeights_[curr_z]
                                : zHeights_[curr_z] - zHeights_[z];
      last_length = length;
      bool shape = edge.routeShapeCostVia;
      bool fixed = edge.fixedShapeCostVia;
      if (kNdr && use_ndr) {
        shape |= edge.routeShapeCostViaNDR;
        fixed |= edge.fixedShapeCostViaNDR;
      }
      const unsigned int kind
          = static_cast<unsigned int>(edge.hasEdgeCostUp)
            | static_cast<unsigned int>(shape) << 1
            | static_cast<unsigned int>(edge.markerCostVia) << 2
            | static_cast<unsigned int>(fixed) << 3
            | static_cast<unsigned int>(!nodeHasGuide(node)) << 4;
      path_cost += length * search.unit_cost.data()[kind];
      if (edge.isBlockedUp) {
        path_cost += layer.block_cost;
      }
      if (!layer.no_via2via) {
        const bool prev_down = !curr.prev_via_up;
        const auto forbidden = [&](const bool is_x) {
          return getTech()->isVia2ViaForbiddenLen(
              curr_z,
              prev_down,
              !up,
              is_x,
              is_x ? curr.v_length_x : curr.v_length_y,
              ndr_);
        };
        bool is_forbidden;
        if (curr.v_length_x == 0 && curr.v_length_y > 0) {
          is_forbidden = forbidden(false);
        } else if (curr.v_length_x > 0 && curr.v_length_y == 0) {
          is_forbidden = forbidden(true);
        } else if (getTech()->isVia2ViaPRL(
                       curr_z, prev_down, !up, false, curr.v_length_y)
                   || getTech()->isVia2ViaPRL(
                       curr_z, prev_down, !up, true, curr.v_length_x)) {
          is_forbidden = forbidden(false) || forbidden(true);
        } else {
          is_forbidden = forbidden(false) && forbidden(true);
        }
        if (is_forbidden) {
          path_cost += search.via2via_cost * length;
        }
      }
      if (is_turn && last_is_planar && !layer.no_via_turn
          && getTech()->isViaForbiddenTurnLen(
              curr_z, !up, last_is_x, curr.t_length, ndr_)) {
        path_cost += search.turn_cost * length;
      }
      v_length_x = 0;
      v_length_y = 0;
      prev_via_up = !up;
      t_length = kMaxCoord;
      cost = path_cost + est_x[x] + est_y[y] + search.layers.data()[z].est_z
             + (est_x[x] != 0 ? 1 : 0) + (est_y[y] != 0 ? 1 : 0);
    } else {
      const bool is_x = dir == frDirEnum::E || dir == frDirEnum::W;
      const bool forward = dir == frDirEnum::E || dir == frDirEnum::N;
      const frMIdx step = forward ? 1 : -1;
      const frMIdx step_x = is_x ? step : 0;
      const frMIdx step_y = is_x ? 0 : step;
      // A neighbor along the layer's line is the adjacent index; one on
      // another line is looked up, since lines are stored apart.
      const bool on_line = is_x == layer.is_horz;
      x += step_x;
      y += step_y;
      node_idx = on_line ? curr.node + step : get_index(layer, x, y);
      Node node = nodes[node_idx];
      const bool crosses = !isSearchStop(node);
      if (!crosses && (node.isSrc || node.prevDir != 0)) {
        continue;
      }
      // A step that crosses pass-through nodes leaves a source on the same
      // track, so it gets the same check as a step from a non-source node.
      if (kNdr && layer.ndr_half_width != 0 && (crosses || !curr_node.isSrc)) {
        const frCoord half_width = layer.ndr_half_width;
        if (is_x ? (y_coords[y] - half_width < dieBox_.yMin()
                    || y_coords[y] + half_width > dieBox_.yMax())
                 : (x_coords[x] - half_width < dieBox_.xMin()
                    || x_coords[x] + half_width > dieBox_.xMax())) {
          continue;
        }
      }
      const frCoord first_length
          = is_x ? std::abs(x_coords[x] - x_coords[curr_x])
                 : std::abs(y_coords[y] - y_coords[curr_y]);
      frCoord step_length = first_length;
      last_length = first_length;
      path_cost
          += planar_cost(curr_node, node, forward, is_x, use_ndr, first_length);
      if (crosses) {
        // Cross pass-through nodes up to the next search stop, as if each
        // edge were its own step.
        do {
          const Node prev = node;
          const bool prev_use_ndr = kNdr && use_ndr_costs(x, y, curr_z);
          const frCoord prev_coord = is_x ? x_coords[x] : y_coords[y];
          x += step_x;
          y += step_y;
          last_length
              = std::abs((is_x ? x_coords[x] : y_coords[y]) - prev_coord);
          node_idx = on_line ? node_idx + step : get_index(layer, x, y);
          node = nodes[node_idx];
          path_cost += planar_cost(
              prev, node, forward, is_x, prev_use_ndr, last_length);
          step_length += last_length;
        } while (!isSearchStop(node));
        if (node.isSrc || node.prevDir != 0) {
          continue;
        }
      }
      if (is_turn && last_is_planar && !layer.no_via_turn
          && getTech()->isViaForbiddenTurnLen(
              curr_z,
              !curr.prev_via_up,
              last_is_x,
              last_is_x ? curr.v_length_x : curr.v_length_y,
              ndr_)) {
        path_cost += search.turn_cost * first_length;
      }
      v_length_x = curr.v_length_x;
      v_length_y = curr.v_length_y;
      if (v_length_x != kMaxCoord && v_length_y != kMaxCoord) {
        (is_x ? v_length_x : v_length_y) += step_length;
      }
      prev_via_up = curr.prev_via_up;
      if (is_turn) {
        t_length = step_length;
      } else if (curr.t_length != kMaxCoord) {
        t_length = curr.t_length + step_length;
      } else {
        t_length = kMaxCoord;
      }
      const frCost est_other = is_x ? est_y[y] : est_x[x];
      cost = path_cost + est_x[x] + est_y[y] + layer.est_z
             + (est_other != 0 ? 1 : 0) + (layer.est_z != 0 ? 1 : 0);
    }
    if (z == search.forbidden_layer
        && search.forbidden_lines.data()[search.forbidden_is_horz ? y : x]) {
      cost += search.via2via_cost * last_length;
    }

    if (commit_tail) {
      nodes[tail_node].prevDir = tail_dir;
      dirtyPrevDirs_.push_back(tail_node);
      commit_tail = false;
    }
    const uint32_t next_slot = wavefront.allocate();
    CompactWavefront::Entry& next = wavefront.entry(next_slot);
    next.cost = cost;
    next.dist = search.dist_x.data()[x] + search.dist_y.data()[y];
    next.path_cost = path_cost;
    next.v_length_x = v_length_x;
    next.v_length_y = v_length_y;
    next.t_length = t_length;
    next.node = node_idx;
    next.parent = curr.node;
    next.x = x;
    next.y = y;
    next.z = z;
    next.buffer = ((curr.buffer << DIRBITSIZE) | (bit + 1))
                  & ((1u << WAVEFRONTBITSIZE) - 1);
    next.prev_via_up = prev_via_up;
    next.taper
        = src_taper && src_taper->contains(x, y, z) ? curr.taper : uint8_t{0};
    const uint64_t rank = CompactWavefront::getRank(next);
    if (best == kNone) {
      best = next_slot;
      best_rank = rank;
    } else if (rank < best_rank
               || (rank == best_rank
                   && wavefront.beforeOnTie(next, wavefront.entry(best)))) {
      wavefront.push(best);
      best = next_slot;
      best_rank = rank;
    } else {
      wavefront.push(next_slot);
    }
  }
  if (best != kNone && !wavefront.isNext(best, best_rank)) {
    wavefront.push(best);
    return kNone;
  }
  return best;
}

template <bool kNdr>
std::optional<bool> FlexGridGraph::searchCompact(
    const std::vector<FlexMazeIdx>& sources,
    const std::map<FlexMazeIdx, frBox3D*>* taper_boxes,
    const FlexMazeIdx& dst_idx1,
    const FlexMazeIdx& dst_idx2,
    const odb::Point& center_pt,
    const bool route_with_jumpers,
    FlexMazeIdx& found,
    BackTraceBuffer& buffer)
{
  constexpr uint32_t kNone = CompactWavefront::kNone;
  constexpr frCoord kMaxCoord = std::numeric_limits<frCoord>::max();
  // One set of buffers per thread serves all workers.
  static thread_local CompactWavefront wavefront;
  static thread_local CompactSearch search;
  initCompactSearch(search, dst_idx1, dst_idx2, center_pt, route_with_jumpers);

  const auto get_est = [](const FlexMazeIdx& idx) {
    return search.est_x[idx.x()] + search.est_y[idx.y()]
           + search.layers[idx.z()].est_z;
  };
  frCost base = std::numeric_limits<frCost>::max();
  for (const FlexMazeIdx& idx : sources) {
    base = std::min(base, get_est(idx));
  }
  search.taper_boxes.clear();
  const auto get_taper = [&](const FlexMazeIdx& idx) {
    if (taper_boxes == nullptr) {
      return size_t{0};
    }
    const auto it = taper_boxes->find(idx);
    if (it == taper_boxes->end() || it->second == nullptr) {
      return size_t{0};
    }
    auto& boxes = search.taper_boxes;
    const auto box = std::ranges::find(boxes, it->second);
    const size_t number = box - boxes.begin() + 1;
    if (box == boxes.end()) {
      boxes.push_back(it->second);
    }
    return number;
  };
  wavefront.start(base);
  wavefront.reserve(sources.size());
  for (const FlexMazeIdx& idx : sources) {
    const size_t taper = get_taper(idx);
    if (taper > std::numeric_limits<uint8_t>::max()) {
      return std::nullopt;
    }
    const uint32_t slot = wavefront.allocate();
    wavefront.entry(slot)
        = {.cost = get_est(idx),
           .dist = search.dist_x[idx.x()] + search.dist_y[idx.y()],
           .path_cost = 0,
           .v_length_x = kMaxCoord,
           .v_length_y = kMaxCoord,
           .t_length = kMaxCoord,
           .node = getIdx(idx.x(), idx.y(), idx.z()),
           .parent = -1,
           .next = kNone,
           .x = static_cast<uint16_t>(idx.x()),
           .y = static_cast<uint16_t>(idx.y()),
           .z = static_cast<uint8_t>(idx.z()),
           .buffer = 0,
           .prev_via_up = true,
           .taper = static_cast<uint8_t>(taper)};
    wavefront.push(slot);
  }

  const Node* const nodes = nodes_.data();
  const auto is_done = [nodes](const CompactWavefront::Entry& entry) {
    return nodes[entry.node].prevDir != 0;
  };
  // The nodes around an entry are read when it is expanded.
  const auto prefetch = [&](const CompactWavefront::Entry& entry) {
    const CompactSearch::Layer& layer = search.layers.data()[entry.z];
    const frMIdx line
        = layer.is_horz ? entry.y - node_y_lo_ : entry.x - node_x_lo_;
    const frMIdx pos
        = layer.is_horz ? entry.x - node_x_lo_ : entry.y - node_y_lo_;
    const frMIdx last_line
        = layer.is_horz ? node_y_hi_ - node_y_lo_ : node_x_hi_ - node_x_lo_;
    if (line > 0) {
      __builtin_prefetch(nodes + layer.line_start[line - 1] + pos);
    }
    if (line < last_line) {
      __builtin_prefetch(nodes + layer.line_start[line + 1] + pos);
    }
    for (const int z : {entry.z - 1, entry.z + 1}) {
      if (z >= 0 && z < search.layers.size()) {
        const CompactSearch::Layer& other = search.layers.data()[z];
        __builtin_prefetch(nodes
                           + (other.is_horz
                                  ? other.line_start[entry.y - node_y_lo_]
                                        + entry.x - node_x_lo_
                                  : other.line_start[entry.x - node_x_lo_]
                                        + entry.y - node_y_lo_));
      }
    }
  };

  // The successor to process next when it bypasses the queue.
  uint32_t slot = kNone;
  while (true) {
    if (slot == kNone) {
      slot = wavefront.pop(is_done);
      if (slot == kNone) {
        return false;
      }
      const uint32_t following = wavefront.peek();
      if (following != kNone) {
        prefetch(wavefront.entry(following));
      }
    }
    if (kNdr && wavefront.isAmbiguous()) {
      return std::nullopt;
    }
    const Node node = nodes[wavefront.entry(slot).node];
    if (node.prevDir != 0) {
      wavefront.release(slot);
      slot = kNone;
      continue;
    }
    if (node.isDst) {
      const CompactWavefront::Entry& entry = wavefront.entry(slot);
      found.set(entry.x, entry.y, entry.z);
      buffer = entry.buffer;
      return true;
    }
    wavefront.reserve(6);
    const uint32_t next = expandCompact<kNdr>(wavefront, search, slot);
    wavefront.release(slot);
    slot = next;
  }
}

std::optional<upstream::FlexWavefrontGrid> FlexGridGraph::expandUp(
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
    bool route_with_jumpers)
{
  FlexMazeIdx nextIdx(gridX, gridY, gridZ);
  // A planar step may cross pass-through nodes: stepLength spans the whole
  // step and lastEdgeLength is the length of its last edge.
  frCoord stepLength = edgeLength;
  frCoord lastEdgeLength = edgeLength;
  if (dir == frDirEnum::E || dir == frDirEnum::W) {
    stepLength = std::abs(xCoords_[gridX] - xCoords_[currGrid.x()]);
    lastEdgeLength = dir == frDirEnum::E
                         ? xCoords_[gridX] - xCoords_[gridX - 1]
                         : xCoords_[gridX + 1] - xCoords_[gridX];
  } else if (dir == frDirEnum::N || dir == frDirEnum::S) {
    stepLength = std::abs(yCoords_[gridY] - yCoords_[currGrid.y()]);
    lastEdgeLength = dir == frDirEnum::N
                         ? yCoords_[gridY] - yCoords_[gridY - 1]
                         : yCoords_[gridY + 1] - yCoords_[gridY];
  }
  // get cost
  const frCost nextEstCost
      = getEstCostUp(nextIdx, dstMazeIdx1, dstMazeIdx2, dir, lastEdgeLength);
  const frCost nextPathCost = getNextPathCostUp(currGrid,
                                              currNode,
                                              nextNode,
                                              dir,
                                              nextIdx,
                                              edgeLength,
                                              layer,
                                              route_with_jumpers);
  odb::Point currPt;
  getPoint(currPt, gridX, gridY);
  frCoord currDist = odb::Point::manhattanDistance(currPt, centerPt);

  // vlength calculation
  frCoord currVLengthX = 0;
  frCoord currVLengthY = 0;
  currGrid.getVLength(currVLengthX, currVLengthY);
  auto nextVLengthX = currVLengthX;
  auto nextVLengthY = currVLengthY;
  bool nextIsPrevViaUp = currGrid.isPrevViaUp();
  if (dir == frDirEnum::U || dir == frDirEnum::D) {
    nextVLengthX = 0;
    nextVLengthY = 0;
    nextIsPrevViaUp
        = (dir == frDirEnum::D);  // up via if current path goes down
  } else {
    if (currVLengthX != std::numeric_limits<frCoord>::max()
        && currVLengthY != std::numeric_limits<frCoord>::max()) {
      if (dir == frDirEnum::W || dir == frDirEnum::E) {
        nextVLengthX += stepLength;
      } else {
        nextVLengthY += stepLength;
      }
    }
  }

  // tlength calculation
  auto currTLength = currGrid.getTLength();
  auto nextTLength = currTLength;
  // if there was a turn, then add tlength
  if (currTLength != std::numeric_limits<frCoord>::max()) {
    nextTLength += stepLength;
  }
  // if current is a turn, then reset tlength
  if (currGrid.getLastDir() != frDirEnum::UNKNOWN
      && currGrid.getLastDir() != dir) {
    nextTLength = stepLength;
  }
  // if current is a via, then reset tlength
  if (dir == frDirEnum::U || dir == frDirEnum::D) {
    nextTLength = std::numeric_limits<frCoord>::max();
  }

  upstream::FlexWavefrontGrid nextWavefrontGrid(
      gridX,
      gridY,
      gridZ,
      nextVLengthX,
      nextVLengthY,
      nextIsPrevViaUp,
      nextTLength,
      currDist,
      nextPathCost,
      wrong_way_watermark_multiplier_ != 1.0f
          ? addWatermarkCosts(nextPathCost, nextEstCost)
          : nextPathCost + nextEstCost,
      currGrid.getBackTraceBuffer());
  if (dir == frDirEnum::U || dir == frDirEnum::D) {
    nextWavefrontGrid.resetLength();
    if (dir == frDirEnum::U) {
      nextWavefrontGrid.setPrevViaUp(false);
    } else {
      nextWavefrontGrid.setPrevViaUp(true);
    }
  }
  if (currGrid.getSrcTaperBox()
      && currGrid.getSrcTaperBox()->contains(nextWavefrontGrid.x(),
                                             nextWavefrontGrid.y(),
                                             nextWavefrontGrid.z())) {
    nextWavefrontGrid.setSrcTaperBox(currGrid.getSrcTaperBox());
  }
  // update wavefront buffer
  auto tailDir = nextWavefrontGrid.shiftAddBuffer(dir);
  // non-buffer enablement is faster for ripup all
  // commit grid prev direction if needed
  bool accepted = true;
  if (tailDir != frDirEnum::UNKNOWN) {
    const auto tailIdx = getTailIdxUp(nextIdx, nextWavefrontGrid);
    const frMIdx tailNodeIdx = getIdx(tailIdx.x(), tailIdx.y(), tailIdx.z());
    const frDirEnum existing
        = static_cast<frDirEnum>(nodes_[tailNodeIdx].prevDir);
    if (existing == frDirEnum::UNKNOWN) {
      nodes_[tailNodeIdx].prevDir = static_cast<uint8_t>(tailDir);
      dirtyPrevDirs_.push_back(tailNodeIdx);
    } else if (existing != tailDir) {
      accepted = false;
    }
  }
  if (accepted && debug_) {
    nextWavefrontGrid.setId(curr_id_++);
    nextWavefrontGrid.setParentId(currGrid.getId());
    static_cast<void>(nextWavefrontGrid);
  }
  if (drWorker_->getDRIter() >= debugMazeIter) {
    std::cout << "Creating " << nextWavefrontGrid.x() << " "
              << nextWavefrontGrid.y() << " " << nextWavefrontGrid.z()
              << " coords: " << xCoords_[nextWavefrontGrid.x()] << " "
              << yCoords_[nextWavefrontGrid.y()] << " cost "
              << nextWavefrontGrid.getCost() << " g "
              << nextWavefrontGrid.getPathCost() << "\n";
  }
  if (!accepted) {
    return std::nullopt;
  }
  return nextWavefrontGrid;
}

std::optional<upstream::FlexWavefrontGrid> FlexGridGraph::expandWavefrontUp(
    upstream::FlexWavefrontGrid& currGrid,
    frMIdx currNodeIdx,
    const FlexMazeIdx& dstMazeIdx1,
    const FlexMazeIdx& dstMazeIdx2,
    const odb::Point& centerPt,
    bool route_with_jumpers)
{
  const frMIdx currX = currGrid.x();
  const frMIdx currY = currGrid.y();
  const frMIdx currZ = currGrid.z();
  const Node& currNode = nodes_[currNodeIdx];
  uint8_t dirs = currNode.adjEdgeMask;
  const frDirEnum lastDir = currGrid.getLastDir();
  if (lastDir != frDirEnum::UNKNOWN) {
    const unsigned int oppBit
        = 1u << (static_cast<unsigned int>(oppositeDir(lastDir)) - 1u);
    dirs = static_cast<uint8_t>(dirs & ~oppBit);
  }
  if (dirs == 0) {
    return std::nullopt;
  }

  const bool isHorz = (getZDir(currZ) == dbTechLayerDir::HORIZONTAL);
  frLayer* const layer = getTech()->getLayer(getLayerNum(currZ));
  const bool wideNdr
      = ndr_ != nullptr
        && ndr_->getWidth(currZ) > static_cast<frCoord>(layer->getWidth());
  const frCoord ndrHalfWidth = wideNdr ? ndr_->getWidth(currZ) / 2 : 0;

  // The highest-ranked successor so far; the others are queued.
  std::optional<upstream::FlexWavefrontGrid> best;
  while (dirs != 0) {
    const int bit = std::countr_zero(dirs);
    dirs = static_cast<uint8_t>(static_cast<unsigned int>(dirs)
                                & (static_cast<unsigned int>(dirs) - 1u));
    const frDirEnum dir = static_cast<frDirEnum>(bit + 1);

    frMIdx nextX = currX;
    frMIdx nextY = currY;
    frMIdx nextZ = currZ;
    frMIdx nextNodeIdx = currNodeIdx;
    frCoord edgeLength = 0;
    switch (dir) {
      case frDirEnum::D:
        nextZ = currZ - 1;
        nextNodeIdx = getIdx(currX, currY, nextZ);
        edgeLength = zHeights_[currZ] - zHeights_[nextZ];
        break;
      // A neighbor along the layer's line is the adjacent index; one on
      // another line is looked up, since lines are stored apart.
      case frDirEnum::S:
        nextY = currY - 1;
        nextNodeIdx = isHorz ? getIdx(currX, nextY, currZ) : currNodeIdx - 1;
        edgeLength = yCoords_[currY] - yCoords_[nextY];
        break;
      case frDirEnum::W:
        nextX = currX - 1;
        nextNodeIdx = isHorz ? currNodeIdx - 1 : getIdx(nextX, currY, currZ);
        edgeLength = xCoords_[currX] - xCoords_[nextX];
        break;
      case frDirEnum::E:
        nextX = currX + 1;
        nextNodeIdx = isHorz ? currNodeIdx + 1 : getIdx(nextX, currY, currZ);
        edgeLength = xCoords_[nextX] - xCoords_[currX];
        break;
      case frDirEnum::N:
        nextY = currY + 1;
        nextNodeIdx = isHorz ? getIdx(currX, nextY, currZ) : currNodeIdx + 1;
        edgeLength = yCoords_[nextY] - yCoords_[currY];
        break;
      case frDirEnum::U:
        nextZ = currZ + 1;
        nextNodeIdx = getIdx(currX, currY, nextZ);
        edgeLength = zHeights_[nextZ] - zHeights_[currZ];
        break;
      default:
        continue;
    }

    const Node& nextNode = nodes_[nextNodeIdx];
    // A planar step crosses pass-through nodes up to the next search stop.
    frMIdx stopX = nextX;
    frMIdx stopY = nextY;
    const Node* stopNode = &nextNode;
    if (!isSearchStop(nextNode)) {
      getNextSearchGrid(stopX, stopY, nextZ, dir);
      stopNode = &nodes_[getIdx(stopX, stopY, nextZ)];
    }
    if (stopNode->isSrc || stopNode->prevDir != 0) {
      continue;
    }
    // A step that crosses pass-through nodes leaves a source on the same
    // track, so it gets the same check as a step from a non-source node.
    const bool crossed = stopNode != &nextNode;
    if (wideNdr && (crossed || !currNode.isSrc)) {
      if ((dir == frDirEnum::N || dir == frDirEnum::S)
          && (xCoords_[currX] - ndrHalfWidth < dieBox_.xMin()
              || xCoords_[currX] + ndrHalfWidth > dieBox_.xMax())) {
        continue;
      }
      if ((dir == frDirEnum::E || dir == frDirEnum::W)
          && (yCoords_[currY] - ndrHalfWidth < dieBox_.yMin()
              || yCoords_[currY] + ndrHalfWidth > dieBox_.yMax())) {
        continue;
      }
    }

    const std::optional<upstream::FlexWavefrontGrid> next = expandUp(currGrid,
                                                         currNode,
                                                         nextNode,
                                                         stopX,
                                                         stopY,
                                                         nextZ,
                                                         edgeLength,
                                                         layer,
                                                         dir,
                                                         dstMazeIdx1,
                                                         dstMazeIdx2,
                                                         centerPt,
                                                         route_with_jumpers);
    if (!next) {
      continue;
    }
    if (best && *next < *best) {
      up_wavefront_->push(*next);
    } else {
      if (best) {
        up_wavefront_->push(*best);
      }
      best = next;
    }
  }
  // Queuing the best successor would only have it popped next when it
  // outranks the queue top. On a tie it is queued, so the queue decides.
  if (best && !up_wavefront_->empty() && !(up_wavefront_->top() < *best)) {
    up_wavefront_->push(*best);
    best.reset();
  }
  return best;
}

frCost FlexGridGraph::getEstCostUp(const FlexMazeIdx& next,
                                 const FlexMazeIdx& dstMazeIdx1,
                                 const FlexMazeIdx& dstMazeIdx2,
                                 const frDirEnum& dir,
                                 frCoord edgeLength) const
{
  const int gridX = next.x();
  const int gridY = next.y();
  const int gridZ = next.z();
  // bend cost
  int bendCnt = 0;
  int forbiddenPenalty = 0;
  odb::Point srcPoint, dstPoint1, dstPoint2;
  getPoint(srcPoint, gridX, gridY);
  getPoint(dstPoint1, dstMazeIdx1.x(), dstMazeIdx1.y());
  getPoint(dstPoint2, dstMazeIdx2.x(), dstMazeIdx2.y());
  frCoord minCostX = std::max(
      {dstPoint1.x() - srcPoint.x(), srcPoint.x() - dstPoint2.x(), 0});
  frCoord minCostY = std::max(
      {dstPoint1.y() - srcPoint.y(), srcPoint.y() - dstPoint2.y(), 0});
  frCoord minCostZ = std::max({getZHeight(dstMazeIdx1.z()) - getZHeight(gridZ),
                               getZHeight(gridZ) - getZHeight(dstMazeIdx2.z()),
                               0});

  bendCnt += (minCostX && dir != frDirEnum::UNKNOWN && dir != frDirEnum::E
              && dir != frDirEnum::W)
                 ? 1
                 : 0;
  bendCnt += (minCostY && dir != frDirEnum::UNKNOWN && dir != frDirEnum::S
              && dir != frDirEnum::N)
                 ? 1
                 : 0;
  bendCnt += (minCostZ && dir != frDirEnum::UNKNOWN && dir != frDirEnum::U
              && dir != frDirEnum::D)
                 ? 1
                 : 0;

  // If we are on the destination layer we will have to wrong way jog or
  // via up/down or down/up so add the cheapest of those to the estimate
  if (gridZ == dstMazeIdx1.z() && dstMazeIdx1.z() == dstMazeIdx2.z()) {
  }

  odb::Point nextPoint;
  getPoint(nextPoint, gridX, gridY);
  // avoid propagating to location that will cause forbidden via spacing to
  // boundary pin
  bool isForbidden = false;
  if (dstMazeIdx1.z() == dstMazeIdx2.z() && gridZ == dstMazeIdx1.z()) {
    auto layerNum = (gridZ + 1) * 2;
    auto layer = getTech()->getLayer(layerNum);
    if (!router_cfg_->USENONPREFTRACKS || layer->isUnidirectional()) {
      bool isH = layer->isHorizontal();
      if (isH && dstMazeIdx1.y() == dstMazeIdx2.y()) {
        auto gap = abs(nextPoint.y() - dstPoint1.y());
        if (gap
            && (layerNum - 2 < router_cfg_->BOTTOM_ROUTING_LAYER
                || getTech()->isVia2ViaForbiddenLen(
                    gridZ - 1, false, false, false, gap, ndr_))
            && (layerNum + 2 > getTech()->getTopLayerNum()
                || getTech()->isVia2ViaForbiddenLen(
                    gridZ + 1, true, true, false, gap, ndr_))) {
          isForbidden = true;
        }
      } else if (!isH && dstMazeIdx1.x() == dstMazeIdx2.x()) {
        auto gap = abs(nextPoint.x() - dstPoint1.x());
        if (gap
            && (layerNum - 2 < router_cfg_->BOTTOM_ROUTING_LAYER
                || getTech()->isVia2ViaForbiddenLen(
                    gridZ - 1, false, false, true, gap, ndr_))
            && (layerNum + 2 > getTech()->getTopLayerNum()
                || getTech()->isVia2ViaForbiddenLen(
                    gridZ + 1, true, true, true, gap, ndr_))) {
          isForbidden = true;
        }
      }
    }
  }
  if (isForbidden) {
    if (drWorker_->getDRIter() >= 3) {
      forbiddenPenalty = 2 * ggMarkerCost_ * edgeLength;
    } else {
      forbiddenPenalty = 2 * ggDRCCost_ * edgeLength;
    }
  }
  return (minCostX + minCostY + minCostZ + bendCnt + forbiddenPenalty);
}

frDirEnum FlexGridGraph::getLastDirUp(
    const std::bitset<WAVEFRONTBITSIZE>& buffer) const
{
  auto currDirVal = buffer.to_ulong() & 0b111u;
  return static_cast<frDirEnum>(currDirVal);
}

frCost FlexGridGraph::getNextPathCostUp(const upstream::FlexWavefrontGrid& currGrid,
                                      const Node& currNode,
                                      const Node& nextNode,
                                      const frDirEnum& dir,
                                      const FlexMazeIdx& stop,
                                      frCoord edgeLength,
                                      frLayer* layer,
                                      bool route_with_jumpers) const
{
  // One test per expansion decides which arithmetic the whole step uses.
  if (wrong_way_watermark_multiplier_ != 1.0f) {
    return getNextPathCostImplUp<true>(currGrid,
                                     currNode,
                                     nextNode,
                                     dir,
                                     stop,
                                     edgeLength,
                                     layer,
                                     route_with_jumpers);
  }
  return getNextPathCostImplUp<false>(currGrid,
                                    currNode,
                                    nextNode,
                                    dir,
                                    stop,
                                    edgeLength,
                                    layer,
                                    route_with_jumpers);
}

template <bool kWatermark>
frCost FlexGridGraph::getNextPathCostImplUp(const upstream::FlexWavefrontGrid& currGrid,
                                          const Node& currNode,
                                          const Node& nextNode,
                                          const frDirEnum& dir,
                                          const FlexMazeIdx& stop,
                                          frCoord edgeLength,
                                          frLayer* layer,
                                          bool route_with_jumpers) const
{
  // The ordinary path keeps the router's 32-bit unsigned arithmetic exactly;
  // the watermark path widens so a saturated edge cannot wrap the total.
  using Cost = std::conditional_t<kWatermark, uint64_t, frCost>;
  frMIdx gridZ = currGrid.z();
  Cost nextPathCost = currGrid.getPathCost();
  // bending cost
  auto currDir = currGrid.getLastDir();

  if (currDir != dir && currDir != frDirEnum::UNKNOWN) {
    // original
    ++nextPathCost;
  }

  // via2viaForbiddenLen enablement
  if (dir == frDirEnum::U || dir == frDirEnum::D) {
    frCoord currVLengthX = 0;
    frCoord currVLengthY = 0;
    currGrid.getVLength(currVLengthX, currVLengthY);
    bool isCurrViaUp = (dir == frDirEnum::U);
    bool isForbiddenVia2Via = false;
    // check only y
    if (currVLengthX == 0 && currVLengthY > 0) {
      isForbiddenVia2Via
          = getTech()->isVia2ViaForbiddenLen(gridZ,
                                             !(currGrid.isPrevViaUp()),
                                             !isCurrViaUp,
                                             false,
                                             currVLengthY,
                                             ndr_);
      // check only x
    } else if (currVLengthX > 0 && currVLengthY == 0) {
      isForbiddenVia2Via
          = getTech()->isVia2ViaForbiddenLen(gridZ,
                                             !(currGrid.isPrevViaUp()),
                                             !isCurrViaUp,
                                             true,
                                             currVLengthX,
                                             ndr_);
      // check both x and y
    } else {
      if (getTech()->isVia2ViaPRL(gridZ,
                                  !(currGrid.isPrevViaUp()),
                                  !isCurrViaUp,
                                  false,
                                  currVLengthY)
          || getTech()->isVia2ViaPRL(gridZ,
                                     !(currGrid.isPrevViaUp()),
                                     !isCurrViaUp,
                                     true,
                                     currVLengthX)) {
        isForbiddenVia2Via
            = getTech()->isVia2ViaForbiddenLen(gridZ,
                                               !(currGrid.isPrevViaUp()),
                                               !isCurrViaUp,
                                               false,
                                               currVLengthY,
                                               ndr_)
              || getTech()->isVia2ViaForbiddenLen(gridZ,
                                                  !(currGrid.isPrevViaUp()),
                                                  !isCurrViaUp,
                                                  true,
                                                  currVLengthX,
                                                  ndr_);
      } else {
        isForbiddenVia2Via
            = getTech()->isVia2ViaForbiddenLen(gridZ,
                                               !(currGrid.isPrevViaUp()),
                                               !isCurrViaUp,
                                               false,
                                               currVLengthY,
                                               ndr_)
              && getTech()->isVia2ViaForbiddenLen(gridZ,
                                                  !(currGrid.isPrevViaUp()),
                                                  !isCurrViaUp,
                                                  true,
                                                  currVLengthX,
                                                  ndr_);
      }
    }

    if (isForbiddenVia2Via) {
      if (drWorker_) {
        if (drWorker_->getDRIter() >= debugMazeIter) {
          std::cout << "isForbiddenVia2Via\n";
        }
        if (drWorker_->getDRIter() >= 3) {
          nextPathCost += Cost{2} * ggMarkerCost_ * edgeLength;
        } else {
          nextPathCost += Cost{2} * ggDRCCost_ * edgeLength;
        }
      }
    }
  }

  // via2turn forbidden len enablement
  frCoord tLength = std::numeric_limits<frCoord>::max();
  frCoord tLengthDummy = 0;
  bool isTLengthViaUp = false;
  bool isForbiddenTLen = false;
  if (currDir != frDirEnum::UNKNOWN && currDir != dir) {
    // next dir is a via
    if (dir == frDirEnum::U || dir == frDirEnum::D) {
      isTLengthViaUp = (dir == frDirEnum::U);
      // if there was a turn before
      if (currDir == frDirEnum::W || currDir == frDirEnum::E) {
        tLength = currGrid.getTLength();
        if (getTech()->isViaForbiddenTurnLen(
                gridZ, !isTLengthViaUp, true, tLength, ndr_)) {
          isForbiddenTLen = true;
        }
      } else if (currDir == frDirEnum::S || currDir == frDirEnum::N) {
        tLength = currGrid.getTLength();
        if (getTech()->isViaForbiddenTurnLen(
                gridZ, !isTLengthViaUp, false, tLength, ndr_)) {
          isForbiddenTLen = true;
        }
      }
      // curr is a planar turn
    } else {
      isTLengthViaUp = currGrid.isPrevViaUp();
      if (currDir == frDirEnum::W || currDir == frDirEnum::E) {
        currGrid.getVLength(tLength, tLengthDummy);
        if (getTech()->isViaForbiddenTurnLen(
                gridZ, !isTLengthViaUp, true, tLength, ndr_)) {
          isForbiddenTLen = true;
        }
      } else if (currDir == frDirEnum::S || currDir == frDirEnum::N) {
        currGrid.getVLength(tLengthDummy, tLength);
        if (getTech()->isViaForbiddenTurnLen(
                gridZ, !isTLengthViaUp, false, tLength, ndr_)) {
          isForbiddenTLen = true;
        }
      }
    }
    if (isForbiddenTLen) {
      if (drWorker_) {
        if (drWorker_->getDRIter() >= debugMazeIter) {
          std::cout << "isForbiddenTLen\n";
        }
        if (drWorker_->getDRIter() >= 3) {
          nextPathCost += Cost{2} * ggDRCCost_ * edgeLength;
        } else {
          nextPathCost += Cost{2} * ggMarkerCost_ * edgeLength;
        }
      }
    }
  }
  nextPathCost += getNodeEdgeCostUp<kWatermark>(currNode,
                                              nextNode,
                                              dir,
                                              gridZ,
                                              edgeLength,
                                              layer,
                                              useNDRCostsUp(currGrid),
                                              route_with_jumpers);
  if (dir != frDirEnum::U && dir != frDirEnum::D) {
    addPassThroughCostsUp<kWatermark>(
        nextPathCost, currGrid, dir, stop, layer, route_with_jumpers);
  }

  if constexpr (kWatermark) {
    // A saturated watermark edge must not wrap when added to the path.
    return saturateWatermarkCost(nextPathCost);
  } else {
    return nextPathCost;
  }
}

template <bool kWatermark>
void FlexGridGraph::addPassThroughCostsUp(
    std::conditional_t<kWatermark, uint64_t, frCost>& pathCost,
    const upstream::FlexWavefrontGrid& currGrid,
    const frDirEnum dir,
    const FlexMazeIdx& stop,
    frLayer* layer,
    const bool route_with_jumpers) const
{
  const frBox3D* src_taper = currGrid.getSrcTaperBox();
  frMIdx x = currGrid.x();
  frMIdx y = currGrid.y();
  frMIdx z = currGrid.z();
  getNextGrid(x, y, z, dir);
  while (x != stop.x() || y != stop.y()) {
    const Node& node = nodes_[getIdx(x, y, z)];
    const bool use_ndr = ndr_ != nullptr
                         && !(src_taper && src_taper->contains(x, y, z))
                         && !(dstTaperBox_ && dstTaperBox_->contains(x, y, z));
    const frMIdx prev_x = x;
    const frMIdx prev_y = y;
    getNextGrid(x, y, z, dir);
    const frCoord length = std::abs(xCoords_[x] - xCoords_[prev_x])
                           + std::abs(yCoords_[y] - yCoords_[prev_y]);
    if constexpr (kWatermark) {
      pathCost = saturateWatermarkCost(pathCost);
    }
    pathCost += getNodeEdgeCostUp<kWatermark>(node,
                                            nodes_[getIdx(x, y, z)],
                                            dir,
                                            z,
                                            length,
                                            layer,
                                            use_ndr,
                                            route_with_jumpers);
  }
}

template <bool kWatermark>
frCost FlexGridGraph::getNodeEdgeCostUp(const Node& currNode,
                                      const Node& nextNode,
                                      frDirEnum dir,
                                      frMIdx gridZ,
                                      frCoord edgeLength,
                                      frLayer* layer,
                                      bool considerNDR,
                                      bool route_with_jumpers) const
{
  const NodeCosts& nextCosts = costs_[&nextNode - nodes_.data()];
  const Node& edgeNode
      = (dir == frDirEnum::E || dir == frDirEnum::N || dir == frDirEnum::U)
            ? currNode
            : nextNode;
  const NodeCosts& edgeCosts = costs_[&edgeNode - nodes_.data()];
  bool gridCost = false;
  bool apCost = false;
  bool blockCost = false;
  bool drcCost = false;
  bool markerCost = false;
  bool shapeCost = false;
  if (dir == frDirEnum::E || dir == frDirEnum::W) {
    gridCost = edgeCosts.hasGridCostEast != 0;
    apCost = edgeCosts.hasApCostEast != 0;
    blockCost = edgeNode.isBlockedEast != 0;
    drcCost = considerNDR ? (nextCosts.routeShapeCostPlanar
                             | nextCosts.routeShapeCostPlanarNDR)
                                != 0
                          : nextCosts.routeShapeCostPlanar != 0;
    markerCost = nextCosts.markerCostPlanar != 0;
    shapeCost = considerNDR ? (nextCosts.fixedShapeCostPlanarHorz
                               | nextCosts.fixedShapeCostPlanarHorzNDR)
                                  != 0
                            : nextCosts.fixedShapeCostPlanarHorz != 0;
  } else if (dir == frDirEnum::N || dir == frDirEnum::S) {
    gridCost = edgeCosts.hasGridCostNorth != 0;
    apCost = edgeCosts.hasApCostNorth != 0;
    blockCost = edgeNode.isBlockedNorth != 0;
    drcCost = considerNDR ? (nextCosts.routeShapeCostPlanar
                             | nextCosts.routeShapeCostPlanarNDR)
                                != 0
                          : nextCosts.routeShapeCostPlanar != 0;
    markerCost = nextCosts.markerCostPlanar != 0;
    shapeCost = considerNDR ? (nextCosts.fixedShapeCostPlanarVert
                               | nextCosts.fixedShapeCostPlanarVertNDR)
                                  != 0
                            : nextCosts.fixedShapeCostPlanarVert != 0;
  } else {
    gridCost = edgeCosts.hasGridCostUp != 0;
    apCost = edgeCosts.hasApCostUp != 0;
    blockCost = edgeNode.isBlockedUp != 0;
    drcCost = considerNDR
                  ? (edgeCosts.routeShapeCostVia | edgeCosts.routeShapeCostViaNDR)
                        != 0
                  : edgeCosts.routeShapeCostVia != 0;
    markerCost = edgeCosts.markerCostVia != 0;
    if (edgeCosts.overrideShapeCostVia) {
      shapeCost = false;
    } else if (considerNDR) {
      shapeCost
          = (edgeCosts.fixedShapeCostVia | edgeCosts.fixedShapeCostViaNDR) != 0;
    } else {
      shapeCost = edgeCosts.fixedShapeCostVia != 0;
    }
  }
  const bool guideCost = nodeHasGuide(nextNode);
  const frUInt4 jumper_cost = route_with_jumpers ? 10 : 1;

  if constexpr (!kWatermark) {
    return edgeLength
           + (gridCost || apCost ? router_cfg_->GRIDCOST * edgeLength : 0)
           + (drcCost ? ggDRCCost_ * edgeLength : 0)
           + (markerCost ? ggMarkerCost_ * edgeLength : 0)
           + (shapeCost ? ggFixedShapeCost_ * edgeLength : 0)
           + (blockCost ? router_cfg_->BLOCKCOST * layer->getMinWidth() * 20
                        : 0)
           + (!guideCost ? (router_cfg_->GUIDECOST * jumper_cost) * edgeLength
                         : 0);
  } else {
    uint64_t gridCostVal = (gridCost || apCost)
                               ? uint64_t{router_cfg_->GRIDCOST} * edgeLength
                               : 0;
    if (isWrongWayEdge(gridZ, dir)) {
      gridCostVal
          = scaledWatermarkCost(uint64_t{router_cfg_->GRIDCOST} * edgeLength,
                                wrong_way_watermark_multiplier_);
    }
    const uint64_t cost
        = static_cast<uint64_t>(edgeLength) + gridCostVal
          + (drcCost ? uint64_t{ggDRCCost_} * edgeLength : 0)
          + (markerCost ? uint64_t{ggMarkerCost_} * edgeLength : 0)
          + (shapeCost ? uint64_t{ggFixedShapeCost_} * edgeLength : 0)
          + (blockCost
                 ? uint64_t{router_cfg_->BLOCKCOST} * layer->getMinWidth() * 20
                 : 0)
          + (!guideCost
                 ? uint64_t{router_cfg_->GUIDECOST} * jumper_cost * edgeLength
                 : 0);
    return saturateWatermarkCost(cost);
  }
}

bool FlexGridGraph::useNDRCostsUp(const upstream::FlexWavefrontGrid& p) const
{
  if (ndr_) {
    if (p.getSrcTaperBox()
        && p.getSrcTaperBox()->contains(p.x(), p.y(), p.z())) {
      return false;
    }
    if (dstTaperBox_ && dstTaperBox_->contains(p.x(), p.y(), p.z())) {
      return false;
    }
    return true;
  }
  return false;
}

FlexMazeIdx FlexGridGraph::getTailIdxUp(const FlexMazeIdx& currIdx,
                                      const upstream::FlexWavefrontGrid& currGrid) const
{
  int gridX = currIdx.x();
  int gridY = currIdx.y();
  int gridZ = currIdx.z();
  auto backTraceBuffer = currGrid.getBackTraceBuffer();
  for (int i = 0; i < WAVEFRONTBUFFERSIZE; ++i) {
    int currDirVal
        = backTraceBuffer.to_ulong()
          - ((backTraceBuffer.to_ulong() >> DIRBITSIZE) << DIRBITSIZE);
    frDirEnum currDir = static_cast<frDirEnum>(currDirVal);
    backTraceBuffer >>= DIRBITSIZE;
    getPrevSearchGrid(gridX, gridY, gridZ, currDir);
  }
  return FlexMazeIdx(gridX, gridY, gridZ);
}

void FlexGridGraph::traceBackPathUp(const upstream::FlexWavefrontGrid& currGrid,
                                  std::vector<FlexMazeIdx>& path,
                                  std::vector<FlexMazeIdx>& root,
                                  FlexMazeIdx& ccMazeIdx1,
                                  FlexMazeIdx& ccMazeIdx2) const
{
  frDirEnum prevDir = frDirEnum::UNKNOWN, currDir = frDirEnum::UNKNOWN;
  int currX = currGrid.x(), currY = currGrid.y(), currZ = currGrid.z();
  // pop content in buffer
  auto backTraceBuffer = currGrid.getBackTraceBuffer();
  for (int i = 0; i < WAVEFRONTBUFFERSIZE; ++i) {
    // current grid is src
    if (isSrc(currX, currY, currZ)) {
      break;
    }
    // get last direction
    currDir = getLastDirUp(backTraceBuffer);
    backTraceBuffer >>= DIRBITSIZE;
    if (currDir == frDirEnum::UNKNOWN) {
      std::cout << "Warning: unexpected direction in tracBackPath\n";
      break;
    }
    root.emplace_back(currX, currY, currZ);
    // push point to path
    if (currDir != prevDir) {
      path.emplace_back(currX, currY, currZ);
    }
    getPrevSearchGrid(currX, currY, currZ, currDir);
    prevDir = currDir;
  }
  // trace back according to grid prev dir
  while (!isSrc(currX, currY, currZ)) {
    // get last direction
    currDir = getPrevAstarNodeDir({currX, currY, currZ});
    root.emplace_back(currX, currY, currZ);
    if (currDir == frDirEnum::UNKNOWN) {
      std::cout << "Warning: unexpected direction in tracBackPath\n";
      break;
    }
    if (currDir != prevDir) {
      path.emplace_back(currX, currY, currZ);
    }
    getPrevSearchGrid(currX, currY, currZ, currDir);
    prevDir = currDir;
  }
  // add final path to src, only add when path exists; no path exists (src =
  // dst)
  if (!path.empty()) {
    path.emplace_back(currX, currY, currZ);
  }
  for (auto& mi : path) {
    ccMazeIdx1.set(std::min(ccMazeIdx1.x(), mi.x()),
                   std::min(ccMazeIdx1.y(), mi.y()),
                   std::min(ccMazeIdx1.z(), mi.z()));
    ccMazeIdx2.set(std::max(ccMazeIdx2.x(), mi.x()),
                   std::max(ccMazeIdx2.y(), mi.y()),
                   std::max(ccMazeIdx2.z(), mi.z()));
  }
}

upstream::FlexWavefrontGrid FlexGridGraph::takeNextUp(
    std::optional<upstream::FlexWavefrontGrid>& bypass)
{
  if (bypass) {
    const upstream::FlexWavefrontGrid next = *bypass;
    bypass.reset();
    return next;
  }
  const upstream::FlexWavefrontGrid next = up_wavefront_->top();
  up_wavefront_->pop();
  return next;
}

bool FlexGridGraph::searchUp(std::vector<FlexMazeIdx>& connComps,
                           drPin* nextPin,
                           std::vector<FlexMazeIdx>& path,
                           FlexMazeIdx& ccMazeIdx1,
                           FlexMazeIdx& ccMazeIdx2,
                           const odb::Point& centerPt,
                           std::map<FlexMazeIdx, frBox3D*>& mazeIdx2TaperBox,
                           bool route_with_jumpers)
{
  if (debug_) {
    dump_file_.open("expansions.dump");
  }
  curr_id_ = 1;
  if (drWorker_->getDRIter() >= debugMazeIter) {
    std::cout << "INIT search: target pin " << nextPin->getName()
              << "\nsource points:\n";
    for (auto& idx : connComps) {
      std::cout << idx.x() << " " << idx.y() << " " << idx.z()
                << " coords: " << xCoords_[idx.x()] << " " << yCoords_[idx.y()]
                << "\n";
    }
  }
  // prep nextPinBox
  frMIdx xDim, yDim, zDim;
  getDim(xDim, yDim, zDim);
  FlexMazeIdx dstMazeIdx1(xDim - 1, yDim - 1, zDim - 1);
  FlexMazeIdx dstMazeIdx2(0, 0, 0);
  for (auto& ap : nextPin->getAccessPatterns()) {
    FlexMazeIdx mi = ap->getMazeIdx();
    dstMazeIdx1.set(std::min(dstMazeIdx1.x(), mi.x()),
                    std::min(dstMazeIdx1.y(), mi.y()),
                    std::min(dstMazeIdx1.z(), mi.z()));
    dstMazeIdx2.set(std::max(dstMazeIdx2.x(), mi.x()),
                    std::max(dstMazeIdx2.y(), mi.y()),
                    std::max(dstMazeIdx2.z(), mi.z()));
  }

  up_wavefront_->cleanup();
  // init wavefront
  odb::Point currPt;
  for (auto& idx : connComps) {
    if (isDst(idx.x(), idx.y(), idx.z())) {
      path.emplace_back(idx.x(), idx.y(), idx.z());
      return true;
    }
    getPoint(currPt, idx.x(), idx.y());
    frCoord currDist = odb::Point::manhattanDistance(currPt, centerPt);
    upstream::FlexWavefrontGrid currGrid(
        idx.x(),
        idx.y(),
        idx.z(),
        std::numeric_limits<frCoord>::max(),
        std::numeric_limits<frCoord>::max(),
        true,
        std::numeric_limits<frCoord>::max(),
        currDist,
        0,
        getEstCostUp(idx, dstMazeIdx1, dstMazeIdx2, frDirEnum::UNKNOWN, 0));
    if (ndr_ && router_cfg_->AUTO_TAPER_NDR_NETS) {
      auto it = mazeIdx2TaperBox.find(idx);
      if (it != mazeIdx2TaperBox.end()) {
        currGrid.setSrcTaperBox(it->second);
      }
    }
    if (debug_) {
      currGrid.setId(curr_id_++);
      static_cast<void>(currGrid);
    }
    up_wavefront_->push(currGrid);
  }
  // The successor to process next when it bypasses the queue.
  std::optional<upstream::FlexWavefrontGrid> bypass;
  while (bypass || !up_wavefront_->empty()) {
    auto currGrid = takeNextUp(bypass);
    if (debug_) {
      static_cast<void>(currGrid);
    }
    const frMIdx currNodeIdx = getIdx(currGrid.x(), currGrid.y(), currGrid.z());
    const Node& currNode = nodes_[currNodeIdx];
    if (currNode.prevDir != 0) {
      continue;
    }
    if (graphics_) {
      
    }
    if (drWorker_->getDRIter() >= debugMazeIter) {
      std::cout << "Expanding " << currGrid.x() << " " << currGrid.y() << " "
                << currGrid.z() << " coords: " << xCoords_[currGrid.x()] << " "
                << yCoords_[currGrid.y()] << " cost " << currGrid.getCost()
                << " g " << currGrid.getPathCost() << "\n";
    }
    if (currNode.isDst) {
      traceBackPathUp(currGrid, path, connComps, ccMazeIdx1, ccMazeIdx2);
      return true;
    }
    // expand and update wavefront
    bypass = expandWavefrontUp(currGrid,
                             currNodeIdx,
                             dstMazeIdx1,
                             dstMazeIdx2,
                             centerPt,
                             route_with_jumpers);
  }
  return false;
}

bool FlexGridGraph::search(std::vector<FlexMazeIdx>& connComps,
                           drPin* nextPin,
                           std::vector<FlexMazeIdx>& path,
                           FlexMazeIdx& ccMazeIdx1,
                           FlexMazeIdx& ccMazeIdx2,
                           const odb::Point& centerPt,
                           std::map<FlexMazeIdx, frBox3D*>& mazeIdx2TaperBox,
                           bool route_with_jumpers)
{
  if (verify_ == 0) {
    // Self-check: run the search of the base version and this one, and compare
    // all they produce.
    enum Kind { kAll, kPath, kNdr, kSrcTaper, kPinTaper, kBothTaper, kFallback, kJumper, kWatermark, kNumKinds };
    static std::atomic<long> counts[kNumKinds];
    struct Report
    {
      ~Report()
      {
        std::cerr << "SEARCH_CHECK same " << counts[kAll] << " | with path "
                  << counts[kPath] << " | non-default rule " << counts[kNdr]
                  << " | source taper " << counts[kSrcTaper]
                  << " | pin taper " << counts[kPinTaper]
                  << " | both tapers " << counts[kBothTaper]
                  << " | fallback " << counts[kFallback] << " | jumpers "
                  << counts[kJumper] << " | watermark " << counts[kWatermark]
                  << "\n";
      }
    };
    static Report report;
    const size_t dirty = dirtyPrevDirs_.size();
    const auto run = [&](const bool up) {
      std::vector<FlexMazeIdx> cc = connComps;
      std::vector<FlexMazeIdx> p = path;
      FlexMazeIdx i1 = ccMazeIdx1;
      FlexMazeIdx i2 = ccMazeIdx2;
      bool ok = false;
      if (up) {
        upstream::FlexWavefront queue;
        up_wavefront_ = &queue;
        ok = searchUp(cc, nextPin, p, i1, i2, centerPt, mazeIdx2TaperBox, route_with_jumpers);
        up_wavefront_ = nullptr;
      } else {
        verify_ = 1;
        ok = search(cc, nextPin, p, i1, i2, centerPt, mazeIdx2TaperBox, route_with_jumpers);
        verify_ = 0;
      }
      std::vector<std::pair<frMIdx, int>> dirs;
      for (size_t i = dirty; i < dirtyPrevDirs_.size(); ++i) {
        dirs.emplace_back(dirtyPrevDirs_[i], static_cast<int>(nodes_[dirtyPrevDirs_[i]].prevDir));
        nodes_[dirtyPrevDirs_[i]].prevDir = 0;
      }
      dirtyPrevDirs_.resize(dirty);
      return std::make_tuple(ok, cc, p, i1, i2, dirs);
    };
    bool src_taper = false;
    for (const auto& idx : connComps) {
      src_taper |= ndr_ && router_cfg_->AUTO_TAPER_NDR_NETS
                   && mazeIdx2TaperBox.contains(idx);
    }
    const bool pin_taper = ndr_ && dstTaperBox_;
    const auto a = run(true);
    const auto b = run(false);
    if (a != b) {
      std::cerr << "SEARCH_CHECK different: path "
                << (std::get<2>(a) == std::get<2>(b)) << " directions "
                << (std::get<5>(a) == std::get<5>(b)) << " rule "
                << (ndr_ != nullptr) << " tapers " << src_taper << pin_taper
                << " fallback " << verify_fallback_ << "\n";
      std::abort();
    }
    ++counts[kAll];
    counts[kPath] += std::get<0>(a);
    counts[kNdr] += ndr_ != nullptr;
    counts[kSrcTaper] += src_taper;
    counts[kPinTaper] += pin_taper;
    counts[kBothTaper] += src_taper && pin_taper;
    counts[kFallback] += verify_fallback_;
    counts[kJumper] += route_with_jumpers;
    counts[kWatermark] += wrong_way_watermark_multiplier_ != 1.0f;
    verify_fallback_ = 0;
    verify_ = 1;
    const bool ok = search(connComps, nextPin, path, ccMazeIdx1, ccMazeIdx2, centerPt, mazeIdx2TaperBox, route_with_jumpers);
    verify_ = 0;
    verify_fallback_ = 0;
    return ok;
  }
  if (debug_) {
    dump_file_.open("expansions.dump");
  }
  curr_id_ = 1;
  if (drWorker_->getDRIter() >= debugMazeIter) {
    std::cout << "INIT search: target pin " << nextPin->getName()
              << "\nsource points:\n";
    for (auto& idx : connComps) {
      std::cout << idx.x() << " " << idx.y() << " " << idx.z()
                << " coords: " << xCoords_[idx.x()] << " " << yCoords_[idx.y()]
                << "\n";
    }
  }
  // prep nextPinBox
  frMIdx xDim, yDim, zDim;
  getDim(xDim, yDim, zDim);
  FlexMazeIdx dstMazeIdx1(xDim - 1, yDim - 1, zDim - 1);
  FlexMazeIdx dstMazeIdx2(0, 0, 0);
  for (auto& ap : nextPin->getAccessPatterns()) {
    FlexMazeIdx mi = ap->getMazeIdx();
    dstMazeIdx1.set(std::min(dstMazeIdx1.x(), mi.x()),
                    std::min(dstMazeIdx1.y(), mi.y()),
                    std::min(dstMazeIdx1.z(), mi.z()));
    dstMazeIdx2.set(std::max(dstMazeIdx2.x(), mi.x()),
                    std::max(dstMazeIdx2.y(), mi.y()),
                    std::max(dstMazeIdx2.z(), mi.z()));
  }

  wavefront_.cleanup();
  // init wavefront
  for (const auto& idx : connComps) {
    if (isDst(idx.x(), idx.y(), idx.z())) {
      path.emplace_back(idx.x(), idx.y(), idx.z());
      return true;
    }
  }
  // connComps holds many cells more than once. Sources never get a prevDir, so
  // each copy would be expanded again, to no effect. The queue order is total
  // but for the taper box, so with taper boxes leave the sources as they are.
  std::vector<FlexMazeIdx> sources = connComps;
  if (!(ndr_ && router_cfg_->AUTO_TAPER_NDR_NETS)) {
    std::ranges::sort(sources, std::less<>{});
    const auto dups = std::ranges::unique(sources);
    sources.erase(dups.begin(), dups.end());
  }
  if (!debug_ && graphics_ == nullptr && wrong_way_watermark_multiplier_ == 1.0f
      && drWorker_->getDRIter() < debugMazeIter
      && xDim <= std::numeric_limits<uint16_t>::max()
      && yDim <= std::numeric_limits<uint16_t>::max()
      && zDim <= std::numeric_limits<uint8_t>::max()) {
    const auto* taper_boxes = ndr_ && router_cfg_->AUTO_TAPER_NDR_NETS
                                  ? &mazeIdx2TaperBox
                                  : nullptr;
    const size_t num_dirty = dirtyPrevDirs_.size();
    FlexMazeIdx found;
    BackTraceBuffer buffer = 0;
    const std::optional<bool> has_path
        = ndr_ ? searchCompact<true>(sources,
                                     taper_boxes,
                                     dstMazeIdx1,
                                     dstMazeIdx2,
                                     centerPt,
                                     route_with_jumpers,
                                     found,
                                     buffer)
               : searchCompact<false>(sources,
                                      taper_boxes,
                                      dstMazeIdx1,
                                      dstMazeIdx2,
                                      centerPt,
                                      route_with_jumpers,
                                      found,
                                      buffer);
    if (has_path) {
      if (*has_path) {
        const FlexWavefrontGrid last(
            found.x(), found.y(), found.z(), 0, 0, false, 0, 0, 0, 0, buffer);
        traceBackPath(last, path, connComps, ccMazeIdx1, ccMazeIdx2);
      }
      return *has_path;
    }
    // The order of the search depends on the layout of the plain queue. Undo
    // and start again with that one.
    for (size_t i = num_dirty; i < dirtyPrevDirs_.size(); ++i) {
      nodes_[dirtyPrevDirs_[i]].prevDir = 0;
    }
    dirtyPrevDirs_.resize(num_dirty);
    verify_fallback_ = 1;
  }
  odb::Point currPt;
  for (const auto& idx : sources) {
    getPoint(currPt, idx.x(), idx.y());
    frCoord currDist = odb::Point::manhattanDistance(currPt, centerPt);
    FlexWavefrontGrid currGrid(
        idx.x(),
        idx.y(),
        idx.z(),
        std::numeric_limits<frCoord>::max(),
        std::numeric_limits<frCoord>::max(),
        true,
        std::numeric_limits<frCoord>::max(),
        currDist,
        0,
        getEstCost(idx, dstMazeIdx1, dstMazeIdx2, frDirEnum::UNKNOWN, 0));
    if (ndr_ && router_cfg_->AUTO_TAPER_NDR_NETS) {
      auto it = mazeIdx2TaperBox.find(idx);
      if (it != mazeIdx2TaperBox.end()) {
        currGrid.setSrcTaperBox(it->second);
      }
    }
    if (debug_) {
      currGrid.setId(curr_id_++);
      printExpansion(currGrid, "Pushing");
    }
    wavefront_.push(currGrid);
  }
  // The successor to process next when it bypasses the queue.
  std::optional<FlexWavefrontGrid> bypass;
  while (bypass || !wavefront_.empty()) {
    auto currGrid = takeNext(bypass);
    if (debug_) {
      printExpansion(currGrid, "Popping");
    }
    const frMIdx currNodeIdx = getIdx(currGrid.x(), currGrid.y(), currGrid.z());
    const Node& currNode = nodes_[currNodeIdx];
    if (currNode.prevDir != 0) {
      continue;
    }
    if (graphics_) {
      graphics_->searchNode(this, currGrid);
    }
    if (drWorker_->getDRIter() >= debugMazeIter) {
      std::cout << "Expanding " << currGrid.x() << " " << currGrid.y() << " "
                << currGrid.z() << " coords: " << xCoords_[currGrid.x()] << " "
                << yCoords_[currGrid.y()] << " cost " << currGrid.getCost()
                << " g " << currGrid.getPathCost() << "\n";
    }
    if (currNode.isDst) {
      traceBackPath(currGrid, path, connComps, ccMazeIdx1, ccMazeIdx2);
      return true;
    }
    // expand and update wavefront
    bypass = expandWavefront(currGrid,
                             currNodeIdx,
                             dstMazeIdx1,
                             dstMazeIdx2,
                             centerPt,
                             route_with_jumpers);
  }
  return false;
}

}  // namespace drt
