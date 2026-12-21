// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2019-2025, The OpenROAD Authors

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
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
    backTraceBuffer_
        = ((backTraceBuffer_ << DIRBITSIZE) | static_cast<BackTraceBuffer>(dir))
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

// Queue of the maze search in compact form. It pops in the order of
// FlexWavefrontGrid::operator<. Most entries that a search queues are never
// popped, so entries that cost more than the current bucket wait unsorted in a
// list per cost range; only the current range is kept in a heap.
class CompactWavefront
{
 public:
  static constexpr uint32_t kNone = ~uint32_t{0};

  struct Entry
  {
    frCost cost;  // path + est cost
    frCoord dist;
    frCost path_cost;
    frCoord v_length_x;
    frCoord v_length_y;
    frCoord t_length;
    frMIdx node;    // index of the entry's node
    frMIdx parent;  // index of the node it was reached from, or -1
    uint32_t next;  // next slot in the bucket or in the free list
    uint16_t x;
    uint16_t y;
    uint8_t z;
    uint8_t buffer;  // BackTraceBuffer
    bool prev_via_up;
  };

  Entry& entry(uint32_t slot) { return entries_[slot]; }
  const Entry& entry(uint32_t slot) const { return entries_[slot]; }

  // Starts a search whose lowest cost at the start is base.
  void start(const frCost base)
  {
    if (buckets_.empty()) {
      buckets_.assign(kNumBuckets, kNone);
    }
    std::fill_n(buckets_.begin(), max_bucket_ + 1, kNone);
    heap_.clear();
    free_ = kNone;
    unused_ = 0;
    size_ = 0;
    overflow_ = kNone;
    base_ = base;
    current_ = 0;
    max_bucket_ = 0;
  }
  // Makes sure that count calls of allocate() succeed.
  void reserve(const uint32_t count)
  {
    const size_t needed = static_cast<size_t>(unused_) + count;
    if (needed > entry_count_) {
      grow(needed);
    }
  }
  // Returns a slot. Never moves entries.
  uint32_t allocate()
  {
    if (free_ != kNone) {
      const uint32_t slot = free_;
      free_ = entries_[slot].next;
      return slot;
    }
    return unused_++;
  }
  void release(const uint32_t slot)
  {
    entries_[slot].next = free_;
    free_ = slot;
  }
  static uint64_t getRank(const frCost cost, const frCoord dist)
  {
    static_assert(sizeof(frCost) == 4 && sizeof(frCoord) == 4);
    return (static_cast<uint64_t>(cost) << 32)
           | (static_cast<uint32_t>(dist) ^ 0x80000000u);
  }
  static uint64_t getRank(const Entry& entry)
  {
    return getRank(entry.cost, entry.dist);
  }
  // True when a is to be popped before b, given the same cost and distance.
  static bool beforeOnTie(const Entry& a, const Entry& b)
  {
    if (a.z != b.z) {
      return a.z > b.z;
    }
    if (a.path_cost != b.path_cost) {
      return a.path_cost > b.path_cost;
    }
    if (a.x != b.x) {
      return a.x < b.x;
    }
    if (a.y != b.y) {
      return a.y < b.y;
    }
    const int a_dir = a.buffer & 0b111;
    const int b_dir = b.buffer & 0b111;
    if (a_dir != b_dir) {
      return a_dir < b_dir;
    }
    if (a.prev_via_up != b.prev_via_up) {
      return !a.prev_via_up;
    }
    if (a.t_length != b.t_length) {
      return a.t_length < b.t_length;
    }
    if (a.v_length_x != b.v_length_x) {
      return a.v_length_x < b.v_length_x;
    }
    if (a.v_length_y != b.v_length_y) {
      return a.v_length_y < b.v_length_y;
    }
    return a.buffer < b.buffer;
  }
  void push(const uint32_t slot)
  {
    ++size_;
    place(slot);
  }
  // True when an entry with this rank would be popped before all queued ones.
  bool isNext(const uint32_t slot, const uint64_t rank) const
  {
    if (getBucket(static_cast<frCost>(rank >> 32)) > current_) {
      // Something cheaper may wait in a bucket.
      return false;
    }
    if (heap_.empty()) {
      return true;
    }
    const Key& top = heap_.front();
    return rank < top.rank
           || (rank == top.rank
               && beforeOnTie(entries_[slot], entries_[top.slot]));
  }
  // Returns the next slot to process, or kNone when the queue is empty.
  // is_done tells which waiting entries can be dropped.
  template <typename IsDone>
  uint32_t pop(const IsDone& is_done)
  {
    if (heap_.empty() && !refill(is_done)) {
      return kNone;
    }
    const uint32_t slot = heap_.front().slot;
    const Key last = heap_.back();
    heap_.pop_back();
    if (!heap_.empty()) {
      siftDown(last);
    }
    --size_;
    return slot;
  }
  // The slot that pop would return next if it is known, otherwise kNone.
  uint32_t peek() const { return heap_.empty() ? kNone : heap_.front().slot; }

 private:
  static constexpr size_t kArity = 4;
  static constexpr int kBucketShift = 5;
  static constexpr uint32_t kNumBuckets = 1u << 16;

  struct Key
  {
    uint64_t rank;  // smaller comes first
    uint32_t slot;
  };

  void grow(size_t needed)
  {
    entry_count_ = std::max({needed, entry_count_ * 2, size_t{4096}});
    entry_storage_.resize(entry_count_);
    entries_ = entry_storage_.data();
  }
  uint32_t getBucket(const frCost cost) const
  {
    return cost < base_ ? 0 : (cost - base_) >> kBucketShift;
  }
  bool before(const Key& a, const Key& b) const
  {
    if (a.rank != b.rank) {
      return a.rank < b.rank;
    }
    return beforeOnTie(entries_[a.slot], entries_[b.slot]);
  }
  void place(const uint32_t slot)
  {
    Entry& entry = entries_[slot];
    const uint32_t bucket = getBucket(entry.cost);
    if (bucket <= current_) {
      siftUp({.rank = getRank(entry), .slot = slot});
      return;
    }
    if (bucket >= kNumBuckets) {
      entry.next = overflow_;
      overflow_ = slot;
      return;
    }
    uint32_t& head = buckets_.data()[bucket];
    entry.next = head;
    head = slot;
    max_bucket_ = std::max(max_bucket_, bucket);
  }
  // Moves the cheapest non-empty bucket to the empty heap.
  template <typename IsDone>
  bool refill(const IsDone& is_done)
  {
    while (heap_.empty()) {
      if (size_ == 0) {
        return false;
      }
      uint32_t bucket = current_ + 1;
      while (bucket <= max_bucket_ && buckets_.data()[bucket] == kNone) {
        ++bucket;
      }
      if (bucket > max_bucket_) {
        rebase();
        continue;
      }
      current_ = bucket;
      uint32_t slot = buckets_.data()[bucket];
      buckets_.data()[bucket] = kNone;
      while (slot != kNone) {
        const Entry& entry = entries_[slot];
        const uint32_t next = entry.next;
        if (next != kNone) {
          __builtin_prefetch(&entries_[next]);
        }
        if (is_done(entry)) {
          --size_;
          release(slot);
        } else {
          siftUp({.rank = getRank(entry), .slot = slot});
        }
        slot = next;
      }
    }
    return true;
  }
  // All that is left costs more than the buckets span: start them anew there.
  void rebase()
  {
    uint32_t slot = overflow_;
    overflow_ = kNone;
    base_ = std::numeric_limits<frCost>::max();
    for (uint32_t i = slot; i != kNone; i = entries_[i].next) {
      base_ = std::min(base_, entries_[i].cost);
    }
    current_ = 0;
    max_bucket_ = 0;
    while (slot != kNone) {
      const uint32_t next = entries_[slot].next;
      place(slot);
      slot = next;
    }
  }
  void siftUp(const Key key)
  {
    size_t pos = heap_.size();
    heap_.push_back(key);
    Key* const heap = heap_.data();
    while (pos > 0) {
      const size_t parent = (pos - 1) / kArity;
      if (!before(key, heap[parent])) {
        break;
      }
      heap[pos] = heap[parent];
      pos = parent;
    }
    heap[pos] = key;
  }
  // Fills the hole at the root, with key in the end.
  void siftDown(const Key key)
  {
    const size_t size = heap_.size();
    Key* const heap = heap_.data();
    size_t pos = 0;
    while (true) {
      const size_t first = pos * kArity + 1;
      if (first >= size) {
        break;
      }
      const size_t last = std::min(first + kArity, size);
      size_t best = first;
      for (size_t child = first + 1; child < last; ++child) {
        if (before(heap[child], heap[best])) {
          best = child;
        }
      }
      if (!before(heap[best], key)) {
        break;
      }
      heap[pos] = heap[best];
      pos = best;
    }
    heap[pos] = key;
  }

  std::vector<Entry> entry_storage_;
  Entry* entries_ = nullptr;
  size_t entry_count_ = 0;
  uint32_t unused_ = 0;  // slots from here on were never handed out
  uint32_t free_ = kNone;
  size_t size_ = 0;
  std::vector<Key> heap_;
  std::vector<uint32_t> buckets_;  // first slot per cost range
  uint32_t overflow_ = kNone;      // first slot beyond the last cost range
  frCost base_ = 0;
  uint32_t current_ = 0;  // the heap holds this range and the ones below it
  uint32_t max_bucket_ = 0;
};

// What stays the same during one maze search.
struct CompactSearch
{
  struct Layer
  {
    const frMIdx* line_start;  // by line number
    bool is_horz;
    bool no_via2via;         // no forbidden via-to-via lengths
    bool no_via_turn;        // no forbidden via-to-turn lengths
    frCost block_cost;       // of a blocked edge
    frCost est_z;            // distance to the destination box in z
    frCoord ndr_half_width;  // 0 when the net has the default width
  };
  std::vector<Layer> layers;
  // By maze index: distance to the destination box and to the center point.
  std::vector<frCost> est_x;
  std::vector<frCost> est_y;
  std::vector<frCoord> dist_x;
  std::vector<frCoord> dist_y;
  // Lines of forbidden_layer that a wire should not use, see getEstCost.
  frMIdx forbidden_layer = -1;
  bool forbidden_is_horz = false;
  std::vector<uint8_t> forbidden_lines;
  // Cost per unit of length by the edge's grid, shape, marker, fixed shape and
  // missing guide cost, in bits 0 to 4.
  std::array<frCost, 32> unit_cost;
  frCost via2via_cost = 0;  // per unit of length
  frCost turn_cost = 0;     // per unit of length
};
}  // namespace drt
