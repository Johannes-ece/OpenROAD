// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2019-2025, The OpenROAD Authors

#pragma once

#include <algorithm>
#include <bitset>
#include <memory>
#include <vector>

#include "db/infra/frBox.h"
#include "dr/FlexMazeTypes.h"
#include "frBaseTypes.h"
#include "global.h"

namespace drt {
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
    return lessPriority(
        cost_, dist_, zIdx_, pathCost_, b.cost_, b.dist_, b.zIdx_, b.pathCost_);
  }
  // Priority order of the wavefront: true if a is expanded after b.
  static bool lessPriority(const frCost cost_a,
                           const frCoord dist_a,
                           const frMIdx z_a,
                           const frCost path_cost_a,
                           const frCost cost_b,
                           const frCoord dist_b,
                           const frMIdx z_b,
                           const frCost path_cost_b)
  {
    if (cost_a != cost_b) {
      return cost_a > cost_b;  // prefer smaller cost
    }
    if (dist_a != dist_b) {
      return dist_a > dist_b;  // prefer routing close to pin gravity center
                               // (centerPt)
    }
    if (z_a != z_b) {
      return z_a < z_b;  // prefer upper layer
    }
    return path_cost_a < path_cost_b;  // prefer larger pathcost, DFS-style
  }
  // getters
  frMIdx x() const { return xIdx_; }
  frMIdx y() const { return yIdx_; }
  frMIdx z() const { return zIdx_; }
  frCost getPathCost() const { return pathCost_; }
  frCost getCost() const { return cost_; }
  frCoord getDist() const { return dist_; }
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

// Priority queue of wavefront grids. The heap holds only the fields
// FlexWavefrontGrid::operator< compares plus a slot in grids_, and runs
// the same std::push_heap/std::pop_heap steps std::priority_queue would,
// so grids are popped in exactly the same order without moving whole
// grids on every heap sift.
class FlexWavefront
{
 public:
  bool empty() const { return heap_.empty(); }
  const FlexWavefrontGrid& top() const { return grids_[heap_.front().slot]; }
  void pop()
  {
    std::pop_heap(heap_.begin(), heap_.end(), KeyLess());
    free_slots_.push_back(heap_.back().slot);
    heap_.pop_back();
  }
  void push(const FlexWavefrontGrid& in)
  {
    unsigned int slot;
    if (free_slots_.empty()) {
      slot = grids_.size();
      grids_.push_back(in);
    } else {
      slot = free_slots_.back();
      free_slots_.pop_back();
      grids_[slot] = in;
    }
    heap_.push_back(
        {in.getCost(), in.getDist(), in.z(), in.getPathCost(), slot});
    std::push_heap(heap_.begin(), heap_.end(), KeyLess());
  }
  unsigned int size() const { return heap_.size(); }
  void cleanup()
  {
    heap_.clear();
    grids_.clear();
    free_slots_.clear();
  }
  void fit()
  {
    cleanup();
    heap_.shrink_to_fit();
    grids_.shrink_to_fit();
    free_slots_.shrink_to_fit();
  }

 private:
  struct Key
  {
    frCost cost;
    frCoord dist;
    frMIdx z;
    frCost path_cost;
    unsigned int slot;
  };
  struct KeyLess
  {
    bool operator()(const Key& a, const Key& b) const
    {
      return FlexWavefrontGrid::lessPriority(
          a.cost, a.dist, a.z, a.path_cost, b.cost, b.dist, b.z, b.path_cost);
    }
  };

  std::vector<Key> heap_;
  std::vector<FlexWavefrontGrid> grids_;
  std::vector<unsigned int> free_slots_;
};
}  // namespace drt
