// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2019-2025, The OpenROAD Authors

#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "db/infra/frBox.h"
#include "dr/FlexMazeTypes.h"
#include "drt-global.h"
#include "frBaseTypes.h"

namespace drt {
// The last WAVEFRONTBUFFERSIZE directions, DIRBITSIZE bits each.
using BackTraceBuffer = uint32_t;
static_assert(WAVEFRONTBITSIZE < 32);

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
                    BackTraceBuffer backTraceBufferIn = 0)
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
    return backTraceBuffer_ > b.backTraceBuffer_;
  }
  // getters
  frMIdx x() const { return xIdx_; }
  frMIdx y() const { return yIdx_; }
  frMIdx z() const { return zIdx_; }
  frCost getPathCost() const { return pathCost_; }
  frCost getCost() const { return cost_; }
  frCoord getDist() const { return dist_; }
  BackTraceBuffer getBackTraceBuffer() const { return backTraceBuffer_; }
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
    return static_cast<frDirEnum>(backTraceBuffer_ & 0b111u);
  }
  bool isBufferFull() const
  {
    return (WAVEFRONTBUFFERHIGHMASK & backTraceBuffer_) != 0;
  }
  frDirEnum shiftAddBuffer(const frDirEnum& dir)
  {
    const auto tail_dir = static_cast<frDirEnum>(
        backTraceBuffer_ >> (WAVEFRONTBITSIZE - DIRBITSIZE));
    backTraceBuffer_ = ((backTraceBuffer_ << DIRBITSIZE)
                        | static_cast<BackTraceBuffer>(dir))
                       & ((1u << WAVEFRONTBITSIZE) - 1);
    return tail_dir;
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
  BackTraceBuffer backTraceBuffer_;
  const frBox3D* srcTaperBox_ = nullptr;
  frUInt4 id_{0};
  frUInt4 parent_id_{0};
};

// Priority queue of wavefront grids. The grids stay in place and a 4-ary heap
// orders small keys, so that a pop touches few cache lines and mostly compares
// single integers. FlexWavefrontGrid::operator< is a total order on everything
// but the taper box, so the pop order does not depend on the heap's layout.
class FlexWavefront
{
 public:
  bool empty() const { return heap_.empty(); }
  const FlexWavefrontGrid& top() const { return grids_[heap_.front().slot]; }
  void pop()
  {
    free_slots_.push_back(heap_.front().slot);
    const Key last = heap_.back();
    heap_.pop_back();
    if (!heap_.empty()) {
      siftDown(last);
    }
  }
  void push(const FlexWavefrontGrid& in)
  {
    frUInt4 slot;
    if (free_slots_.empty()) {
      slot = grids_.size();
      grids_.push_back(in);
    } else {
      slot = free_slots_.back();
      free_slots_.pop_back();
      grids_[slot] = in;
    }
    const Key key{.rank = getRank(in), .slot = slot};
    heap_.push_back(key);
    siftUp(key);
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
  static constexpr size_t kArity = 4;

  struct Key
  {
    uint64_t rank;  // smaller comes first
    frUInt4 slot;
  };

  // The first two criteria of FlexWavefrontGrid::operator<: cost, distance.
  static uint64_t getRank(const FlexWavefrontGrid& grid)
  {
    static_assert(sizeof(frCost) == 4 && sizeof(frCoord) == 4);
    const uint32_t dist = static_cast<uint32_t>(grid.getDist()) ^ 0x80000000u;
    return (static_cast<uint64_t>(grid.getCost()) << 32) | dist;
  }
  // True when a is to be popped before b.
  bool before(const Key& a, const Key& b) const
  {
    if (a.rank != b.rank) {
      return a.rank < b.rank;
    }
    return grids_[b.slot] < grids_[a.slot];
  }
  void siftUp(const Key& key)
  {
    size_t pos = heap_.size() - 1;
    while (pos > 0) {
      const size_t parent = (pos - 1) / kArity;
      if (!before(key, heap_[parent])) {
        break;
      }
      heap_[pos] = heap_[parent];
      pos = parent;
    }
    heap_[pos] = key;
  }
  // Fills the hole at the root, with key in the end.
  void siftDown(const Key& key)
  {
    const size_t size = heap_.size();
    size_t pos = 0;
    while (true) {
      const size_t first = pos * kArity + 1;
      if (first >= size) {
        break;
      }
      const size_t last = std::min(first + kArity, size);
      size_t best = first;
      for (size_t child = first + 1; child < last; ++child) {
        if (before(heap_[child], heap_[best])) {
          best = child;
        }
      }
      if (!before(heap_[best], key)) {
        break;
      }
      heap_[pos] = heap_[best];
      pos = best;
    }
    heap_[pos] = key;
  }

  std::vector<Key> heap_;
  std::vector<FlexWavefrontGrid> grids_;
  std::vector<frUInt4> free_slots_;
};
}  // namespace drt
