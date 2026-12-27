/* Copyright (c) 2013 Kevin L. Stern
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */
#pragma once

#include <bitset>
#include <cmath>
#include <cstdint>
#include <istream>
#include <limits>
#include <vector>
#include <stdexcept>

// -------------------------------------------------------------------------------------------------

// A CoordinateSystem is a Cartesian coordinate system with custom x and y coordinate extents.
// Following are pre-defined CoordinateSystems. A custom CoordinateSystem can be defined by creating
// a class with a static function GetRanges which initializes an x and y coordinate extent array.

// The GeoHash and related primitives are templated so that their CoordinateSystem is part of their
// type. This CoordinateSystem gives latitude/longitude in degrees.
class GeoDegreeCoordinateSystem {
public:
  static void GetRanges(double xrange[2], double yrange[2]) {
    xrange[0] = -180;
    xrange[1] = 180;
    yrange[0] = -90;
    yrange[1] = 90;
  }
};

// The GeoHash and related primitives are templated so that their CoordinateSystem is part of their
// type. This CoordinateSystem gives latitude/longitude in radians.
class GeoRadianCoordinateSystem {
public:
  static void GetRanges(double xrange[2], double yrange[2]) {
    xrange[0] = -M_PI;
    xrange[1] = M_PI;
    yrange[0] = -M_PI_2;
    yrange[1] = M_PI_2;
  }
};

// -------------------------------------------------------------------------------------------------

// A GeoPoint is a two dimensional vector of type double which represents a point in
// CoordinateSystem.
template <typename CoordinateSystem>
class GeoPoint {
public:
  GeoPoint() : x_(0), y_(0) {}

  GeoPoint(double x, double y) : x_(x), y_(y) {}

  GeoPoint(const GeoPoint<CoordinateSystem>& point) : x_(point.x_), y_(point.y_) {}

  GeoPoint<CoordinateSystem>& operator=(const GeoPoint<CoordinateSystem>& point) {
    x_ = point.x_;
    y_ = point.y_;
    return *this;
  }

  bool operator==(const GeoPoint<CoordinateSystem>& point) const {
    return x_ == point.x_ && y_ == point.y_;
  }

  // Get the x coordinate.
  double x() const {
    return x_;
  }

  // Get the y coordinate.
  double y() const {
    return y_;
  }

private:
  double x_, y_;

  // For pretty printing.
  friend std::ostream& operator<<(std::ostream& out, const GeoPoint<CoordinateSystem>& point) {
    out << "(" << point.x_ << "," << point.y_ << ")";
    return out;
  }
};

namespace std {
template <typename CoordinateSystem>
class hash<GeoPoint<CoordinateSystem>> {
public:
  size_t operator()(const GeoPoint<CoordinateSystem>& point) const {
    size_t result = 31;
    result = 31 * result + std::hash<double>()(point.x());
    result = 31 * result + std::hash<double>()(point.y());
    return result;
  }
};
}

// -------------------------------------------------------------------------------------------------

// A GeoRectangle represents the rectangle defined by a lower-left and an upper-right GeoPoint
// within CoordinateSystem.
template <typename CoordinateSystem>
class GeoRectangle {
public:
  GeoRectangle() {}

  GeoRectangle(double ll_x, double ll_y, double ur_x, double ur_y)
      : ll_(ll_x, ll_y), ur_(ur_x, ur_y) {}

  GeoRectangle(GeoPoint<CoordinateSystem> ll, GeoPoint<CoordinateSystem> ur) : ll_(ll), ur_(ur) {}

  GeoRectangle(const GeoRectangle<CoordinateSystem>& rect) : ll_(rect.ll_), ur_(rect.ur_) {}

  GeoRectangle<CoordinateSystem>& operator=(const GeoRectangle<CoordinateSystem>& rect) {
    ll_ = rect.ll_;
    ur_ = rect.ur_;
    return *this;
  }

  bool operator==(const GeoRectangle<CoordinateSystem>& rect) const {
    return ll_ == rect.ll_ && ur_ == rect.ur_;
  }

  // Get the lower-left GeoPoint.
  const GeoPoint<CoordinateSystem>& ll() const {
    return ll_;
  }

  // Get the upper-right GeoPoint.
  const GeoPoint<CoordinateSystem>& ur() const {
    return ur_;
  }

  // Test whether or not this rectangle contains point.
  bool contains(const GeoPoint<CoordinateSystem>& point) const {
    return ll_.x() <= point.x() && point.x() <= ur_.x()
        && ll_.y() <= point.y() && point.y() <= ur_.y();
  }

  // Test whether or not this rectangle intersects rect.
  bool intersects(const GeoRectangle<CoordinateSystem> rect) const {
    return !(rect.ll_.x() > ur_.x() || rect.ur_.x() < ll_.x()
        || rect.ll_.y() > ur_.y() || rect.ur_.y() < ll_.y());
  }

private:
  GeoPoint<CoordinateSystem> ll_, ur_;

  // For pretty printing.
  friend std::ostream& operator<<(std::ostream& out, const GeoRectangle<CoordinateSystem>& rect) {
    out << "Rectangle[" << rect.ll_ << "," << rect.ur_ << "]";
    return out;
  }
};

namespace std {
template <typename CoordinateSystem>
class hash<GeoRectangle<CoordinateSystem>> {
public:
  size_t operator()(const GeoRectangle<CoordinateSystem>& rect) const {
    size_t result = 31;
    result = 31 * result + std::hash<GeoPoint<CoordinateSystem>>()(rect.ll());
    result = 31 * result + std::hash<GeoPoint<CoordinateSystem>>()(rect.ur());
    return result;
  }
};
}

// -------------------------------------------------------------------------------------------------

// GeoHash wraps a HashType geohash value within CoordinateSystem.
template <typename CoordinateSystem, typename HashType>
class GeoHash {
public:
  GeoHash(HashType value) : value_(value) {}

  GeoHash(const GeoHash& hash) : value_(hash.value_) {}

  GeoHash<CoordinateSystem, HashType>& operator=(const GeoHash<CoordinateSystem, HashType>& hash) {
    value_ = hash.value_;
    return *this;
  }

  bool operator==(const GeoHash<CoordinateSystem, HashType>& hash) const {
    return value_ == hash.value_;
  }

  // Get the hash value.
  HashType value() const {
    return value_;
  }

private:
  HashType value_;
};

namespace std {
template <typename CoordinateSystem, typename HashType>
class hash<GeoHash<CoordinateSystem, HashType>> {
public:
  size_t operator()(const GeoHash<CoordinateSystem, HashType>& hash) const {
    size_t result = 31;
    result = 31 * result + std::hash<HashType>()(hash.value());
    return result;
  }
};
}

// Used for mapping from hash type to coordinate type and for compile-time validation of the hash
// type:
// A 64 bit hash type carries 32 bits from each coordinate.
// A 32 bit hash type carries 16 bits from each coordinate.
// A 16 bit hash type carries 8 bits from each coordinate.
template <typename HashType>
struct HashTypeInterpreter;

template <>
struct HashTypeInterpreter<uint64_t> {
  typedef uint32_t CoordinateType;
};

template <>
struct HashTypeInterpreter<uint32_t> {
  typedef uint16_t CoordinateType;
};

template <>
struct HashTypeInterpreter<uint16_t> {
  typedef uint8_t CoordinateType;
};

// Maps and unmaps points to distances down the Hilbert curve of #bits(sizeof(CoordinateType))
// iterations.
//
// To map a point to its Hilbert value, this implementation operates iteratively by dividing the
// current area into quadrants, calculating the quadrant into which the point falls, and rotating
// the quadrant ordering to match the current Hilbert curve iteration. This process repeats with the
// calculated quadrant for #bits(sizeof(CoordinateType)) iterations.
//
// To map a Hilbert value to a point, this implementation operates iteratively by extracting the
// rotated quadrant from the appropriate two-bits of the Hilbert value and un-rotating based upon
// the Hilbert curve iteration which produced the bits. This process repeats for
// #bits(sizeof(CoordinateType)) iterations.
//
// See http://en.wikipedia.org/wiki/Hilbert_curve for the construction of a Hilbert curve.
// Shared non-templated lookup tables and quadrant/rotation helpers for Hilbert<HashType>.
// Keeping the 4-bit tables here avoids duplicating ~4 KiB of table storage and initialization
// across uint16_t, uint32_t, and uint64_t instantiations.
class HilbertBase {
public:
  enum Rotation {Up, Right, Down, Left};

protected:
  // Packed 16-bit table entry layout:
  //   encode[state][(x4 << 4) | y4] = [next_state (bits 9..8) | h8 (bits 7..0)]
  //   decode[state][d8]             = [next_state (bits 9..8) | x4 (bits 7..4) | y4 (bits 3..0)]
  static const unsigned kStateShift = 8;
  static const uint16_t kHashByteMask = 0xFFu;
  static const unsigned kDecodeXShift = 4;
  static const uint16_t kNibbleMask = 0xFu;

  // Map a single (x, y) bit pair to its unrotated Hilbert quadrant:
  // | 0 | 3 |
  //  -------
  // | 1 | 2 |
  static inline uint8_t quadrant_for_bits(uint8_t xi, uint8_t yi) {
    return static_cast<uint8_t>((xi << 1) | (xi ^ yi ^ 1u));
  }

  // Map an unrotated Hilbert quadrant back to its (x, y) bit pair:
  // | 0 | 3 |
  //  -------
  // | 1 | 2 |
  static inline void bits_for_quadrant(uint8_t quadrant, uint8_t& xi, uint8_t& yi) {
    xi = static_cast<uint8_t>((quadrant >> 1) & 1u);
    yi = static_cast<uint8_t>(((quadrant >> 1) ^ (quadrant ^ 1u)) & 1u);
  }

  // Rotate quadrant according to rotation (involution: rotate(r, rotate(r, q)) == q).
  static inline uint8_t rotate_quadrant(uint8_t rotation, uint8_t quadrant) {
    static const uint8_t kRotate[4][4] = {
      // Up:
      // | 0 | 3 |
      //  -------
      // | 1 | 2 |
      {0, 1, 2, 3},
      // Right:
      // | 2 | 3 |
      //  -------
      // | 1 | 0 |
      {2, 1, 0, 3},
      // Down:
      // | 2 | 1 |
      //  -------
      // | 3 | 0 |
      {2, 3, 0, 1},
      // Left:
      // | 0 | 1 |
      //  -------
      // | 3 | 2 |
      {0, 3, 2, 1}
    };
    return kRotate[rotation][quadrant];
  }

  // Compute the new rotation for quadrant and rotation. The provided quadrant is with respect to
  // rotation:
  // | Left | Right |
  //  --------------
  // |  Up  |   Up  |
  static inline uint8_t next_rotation(uint8_t rotation, uint8_t quadrant) {
    static const uint8_t kNextRotation[4][4] = {
      {Left, Up, Up, Right},     // Up
      {Down, Right, Right, Up},  // Right
      {Right, Down, Down, Left}, // Down
      {Up, Left, Left, Down}     // Left
    };
    return kNextRotation[rotation][quadrant];
  }

  struct Tables {
    // encode[state][(x4 << 4) | y4] = [next_state | h8]
    uint16_t encode[4][256];
    // decode[state][d8] = [next_state | x4 | y4]
    uint16_t decode[4][256];

    Tables() {
      for (uint8_t s = 0; s < 4; ++s) {
        for (uint32_t idx = 0; idx < 256; ++idx) {
          uint32_t x4 = idx >> 4;
          uint32_t y4 = idx & kNibbleMask;
          uint8_t st = s;
          uint32_t h8 = 0;
          for (int b = 3; b >= 0; --b) {
            uint8_t xi = static_cast<uint8_t>((x4 >> b) & 1u);
            uint8_t yi = static_cast<uint8_t>((y4 >> b) & 1u);
            uint8_t quad = quadrant_for_bits(xi, yi);
            uint8_t rot = rotate_quadrant(st, quad);
            st = next_rotation(st, rot);
            h8 = (h8 << 2) | rot;
          }
          encode[s][idx] = static_cast<uint16_t>((static_cast<uint16_t>(st) << kStateShift) | h8);
        }
        for (uint32_t d8 = 0; d8 < 256; ++d8) {
          uint8_t st = s;
          uint32_t x4 = 0;
          uint32_t y4 = 0;
          for (int b = 3; b >= 0; --b) {
            uint8_t quad = static_cast<uint8_t>((d8 >> (b << 1)) & 3u);
            uint8_t unrot = rotate_quadrant(st, quad);
            st = next_rotation(st, quad);
            uint8_t xb = 0;
            uint8_t yb = 0;
            bits_for_quadrant(unrot, xb, yb);
            x4 = (x4 << 1) | xb;
            y4 = (y4 << 1) | yb;
          }
          decode[s][d8] = static_cast<uint16_t>(
              (static_cast<uint16_t>(st) << kStateShift) | (x4 << kDecodeXShift) | y4);
        }
      }
    }
  };

  static const Tables& get_tables() {
    static const Tables tables;
    return tables;
  }
};

template <typename HashType>
class Hilbert : public HilbertBase {
private:
  typedef typename HashTypeInterpreter<HashType>::CoordinateType CoordinateType;

public:
  using HilbertBase::Rotation;

  HashType hilbert(CoordinateType x, CoordinateType y) const {
    const Tables& tables = get_tables();
    HashType result = 0;
    uint8_t state = Up;
    for (int shift = static_cast<int>(sizeof(CoordinateType) << 3) - 4; shift >= 0; shift -= 4) {
      uint32_t idx = (static_cast<uint32_t>((x >> shift) & kNibbleMask) << 4)
                   | static_cast<uint32_t>((y >> shift) & kNibbleMask);
      uint16_t entry = tables.encode[state][idx];
      result = static_cast<HashType>((result << 8) | (entry & kHashByteMask));
      state = static_cast<uint8_t>(entry >> kStateShift);
    }
    return result;
  }

  // Map from the point (x, y) to the length down the Hilbert curve of #bits(sizeof(CoordinateType))
  // iterations.
  // rotations: #bits(sizeof(CoordinateType)) Rotation wide array which will be populated with the
  //            quadrant rotations at each iteration of hilbert curve generation; ignored if
  //            nullptr.
  HashType hilbert(CoordinateType x, CoordinateType y, Rotation* rotations) const {
    if (rotations == nullptr) {
      return hilbert(x, y);
    }
    HashType result = 0;
    uint8_t state = Up;
    for (int i = static_cast<int>(sizeof(CoordinateType) << 3) - 1; i >= 0; --i) {
      uint8_t xi = static_cast<uint8_t>((x >> i) & 1u);
      uint8_t yi = static_cast<uint8_t>((y >> i) & 1u);
      uint8_t quadrant = quadrant_for_bits(xi, yi);
      rotations[i] = static_cast<Rotation>(state);
      uint8_t rotated = rotate_quadrant(state, quadrant);
      state = next_rotation(state, rotated);
      result |= (static_cast<HashType>(rotated) << (i << 1));
    }
    return result;
  }

  void unhilbert(HashType d, CoordinateType& x, CoordinateType& y) const {
    const Tables& tables = get_tables();
    CoordinateType rx = 0;
    CoordinateType ry = 0;
    uint8_t state = Up;
    for (int shift = static_cast<int>(sizeof(HashType) << 3) - 8; shift >= 0; shift -= 8) {
      uint32_t d_byte = static_cast<uint32_t>((d >> shift) & kHashByteMask);
      uint16_t entry = tables.decode[state][d_byte];
      rx = static_cast<CoordinateType>((rx << 4) | ((entry >> kDecodeXShift) & kNibbleMask));
      ry = static_cast<CoordinateType>((ry << 4) | (entry & kNibbleMask));
      state = static_cast<uint8_t>(entry >> kStateShift);
    }
    x = rx;
    y = ry;
  }

  // Map from d, the output of the hilbert function, to the point (x, y).
  // rotations: #bits(sizeof(CoordinateType)) Rotation wide array which will be populated with the
  //            quadrant rotations at each iteration of hilbert curve generation; ignored if
  //            nullptr.
  void unhilbert(HashType d, CoordinateType& x, CoordinateType& y, Rotation* rotations) const {
    if (rotations == nullptr) {
      unhilbert(d, x, y);
      return;
    }
    CoordinateType rx = 0;
    CoordinateType ry = 0;
    uint8_t state = Up;
    for (int i = static_cast<int>(sizeof(CoordinateType) << 3) - 1; i >= 0; --i) {
      rotations[i] = static_cast<Rotation>(state);
      uint8_t quadrant = static_cast<uint8_t>((d >> (i << 1)) & 3u);
      uint8_t unrotated = rotate_quadrant(state, quadrant);
      state = next_rotation(state, quadrant);
      uint8_t xb = 0;
      uint8_t yb = 0;
      bits_for_quadrant(unrotated, xb, yb);
      rx = static_cast<CoordinateType>(rx | (static_cast<CoordinateType>(xb) << i));
      ry = static_cast<CoordinateType>(ry | (static_cast<CoordinateType>(yb) << i));
    }
    x = rx;
    y = ry;
  }
};

// GeoHasher hashes and unhashes GeoPoints. The GeoHash produced by geohashing a point is computed
// as the distance down the Hilbert curve of #bits(sizeof(CoordinateType)) iterations overlaid onto
// the CoordinateSystem's range. Each coordinate is first mapped to a #bits(sizeof(CoordinateType))
// bit integer which represents the coordinate's location within the CoordinateSystem's range as
// follows: The high-order bit gives the coordinate's location relative to the midpoint of the
// range, the next bit gives the coordinate's location relative to the the midpoint of the relevant
// half of the range, and so on. The results of this process are the coordinates within an integer
// coordinate system that spans the CoordinateSystem's range onto which a Hilbert curve can be
// overlaid.
//
// The construction of the Hilbert curve gives the nice property that points which are near one
// another spatially tend to fall near one another on the curve; hence, points that are near one
// another spatially tend to produce GeoHashes that are close in magnitude.
template <typename HashType>
class GeoHasher {
private:
  typedef typename HashTypeInterpreter<HashType>::CoordinateType CoordinateType;

public: 
  // Compute the GeoHash for point.
  template <typename CoordinateSystem>
  GeoHash<CoordinateSystem, HashType> hash(const GeoPoint<CoordinateSystem>& point) const {
    double x_range[2];
    double y_range[2];
    CoordinateSystem::GetRanges(x_range, y_range);

    CoordinateType x = 0;
    CoordinateType y = 0;
    for (int i = (sizeof(CoordinateType) << 3) - 1; i >= 0; --i) {
      double y_mid = (y_range[0] + y_range[1]) / 2.;
      if (point.y() >= y_mid) {
        y |= 1 << i;
        y_range[0] = y_mid;
      } else {
        y_range[1] = y_mid;
      }
      double x_mid = (x_range[0] + x_range[1]) / 2.;
      if (point.x() >= x_mid) {
        x |= 1 << i;
        x_range[0] = x_mid;
      } else {
        x_range[1] = x_mid;
      }
    }
    return hilbert_.hilbert(x, y);
  }

  // Compute the GeoPoint for hash.
  template <typename CoordinateSystem>
  GeoPoint<CoordinateSystem> unhash(const GeoHash<CoordinateSystem, HashType>& hash) const {
    double x_range[2];
    double y_range[2];
    CoordinateSystem::GetRanges(x_range, y_range);

    CoordinateType x = 0;
    CoordinateType y = 0;
    hilbert_.unhilbert(hash.value(), x, y);

    for (int i = (sizeof(CoordinateType) << 3) - 1; i >= 0; --i) {
      double y_mid = (y_range[0] + y_range[1]) / 2.;
      if (y & (1 << i)) {
        y_range[0] = y_mid;
      } else {
        y_range[1] = y_mid;
      }
      double x_mid = (x_range[0] + x_range[1]) / 2.;
      if (x & (1 << i)) {
        x_range[0] = x_mid;
      } else {
        x_range[1] = x_mid;
      }
    }
    return GeoPoint<CoordinateSystem>(x_range[0], y_range[0]);
  }

private:
  Hilbert<HashType> hilbert_;
};

// GeoPrefix represents a GeoHash prefix with a hash value and an offset which gives the number of
// low-order bits that are not part of the prefix.
// The GeoHash itself represents a distance down the Hilbert curve of #bits(sizeof(CoordinateType))
// iterations within CoordinateSystem; distance values that share a prefix are no farther from one
// another than the width of the prefix range.
//
// GeoPrefix provides a convenience method for finding the joint prefix for two GeoHashes and other
// functionality such as giving the bounding box associated with the prefix.
template <typename CoordinateSystem, typename HashType>
class GeoPrefix {
private:
  typedef typename HashTypeInterpreter<HashType>::CoordinateType CoordinateType;

public:
  // Calculate the joint GeoPrefix for h1 and h2.
  static GeoPrefix<CoordinateSystem, HashType> joint_prefix(
      GeoHash<CoordinateSystem, HashType> h1, GeoHash<CoordinateSystem, HashType> h2) {
    uint64_t diff = static_cast<uint64_t>(h1.value() ^ h2.value());
    if (diff == 0) {
      return GeoPrefix<CoordinateSystem, HashType>(h1.value(), 0);
    }
#if defined(__GNUC__) || defined(__clang__)
    uint8_t offset = static_cast<uint8_t>(64 - __builtin_clzll(diff));
#else
    uint8_t offset = 0;
    while (diff != 0) {
      diff >>= 1;
      ++offset;
    }
#endif
    return GeoPrefix<CoordinateSystem, HashType>(h1.value(), offset);
  }

  // Compute a collection of prefixes such that any point within bounds will exhibit a prefix from
  // the collection.
  // prefix_refinement_stop_size: The prefix count at which to stop refining query prefixes.
  static void search_prefixes(const GeoRectangle<CoordinateSystem>& bounds,
                              std::vector<GeoPrefix<CoordinateSystem, HashType>>& prefixes,
                              size_t prefix_refinement_stop_size) {
    GeoHasher<HashType> hasher;
    // The joint prefix between bounds.ll() and bounds.ur() gives a quadrant that contains both
    // points and, therefore, all points within bounds.
    prefixes.push_back(joint_prefix(hasher.hash(bounds.ll()), hasher.hash(bounds.ur())));
    std::vector<GeoPrefix<CoordinateSystem, HashType>> workspace;
    // Split the joint prefix and filter out unnecessary search areas.
    bool stop_splitting = false;
    while (!stop_splitting) {
      size_t prefix_count = prefixes.size();
      for (auto& prefix : prefixes) {
        if (stop_splitting || prefix.offset() == 0) {
          workspace.push_back(prefix);
          // If we're here because prefix.offset() == 0, then no additional splitting will occur.
          stop_splitting = true;
        } else {
          uint8_t new_offset = prefix.offset() - 1;
          --prefix_count;
          // Extend prefix by one bit and select the forks that intersect bounds. Heuristically,
          // this will eliminate an unnecessary half of a prefix that is too coarse.
          for (HashType i : {0, 1}) {
            GeoPrefix<CoordinateSystem, HashType> split(prefix.value() | (i << new_offset),
                                                        new_offset);
            if (bounds.intersects(split.bounds())) {
              workspace.push_back(split);
              ++prefix_count;
            }
          }
          if (prefix_count >= prefix_refinement_stop_size) {
            stop_splitting = true;
          }
        }
      }
      prefixes.swap(workspace);
      workspace.clear();
    }
    // Recombine prefixes that were split but not filtered due to both halves intersecting bounds.
    while (true) {
      size_t i;
      for (i = 0; i < prefixes.size() - 1; ++i) {
        // {prefix}0 and {prefix}1 will be adjacent, if they are both present.
        GeoPrefix<CoordinateSystem, HashType> prefix(prefixes[i].value(), prefixes[i].offset() + 1);
        if (prefixes[i].offset() == prefixes[i + 1].offset() && prefix.applies_to(prefixes[i + 1])) {
          workspace.push_back(prefix);
          ++i;
        } else {
          workspace.push_back(prefixes[i]);
        }
      }
      if (i < prefixes.size()) {
        workspace.push_back(prefixes[i]);
      }
      if (prefixes.size() == workspace.size()) {
        break;
      }
      prefixes.swap(workspace);
      workspace.clear();
    }
  }

  // value is a GeoHash value and offset gives the number of low-order bits to ignore.
  GeoPrefix(HashType value, uint8_t offset) : value_(value), offset_(offset) {
    if (offset == (sizeof(HashType) << 3)) {
      value_ = 0;
    } else {
      value_ &= static_cast<HashType>(0xffffffffffffffffll << offset_);
    }
  }

  GeoPrefix(const GeoPrefix<CoordinateSystem, HashType>& geo_prefix)
      : value_(geo_prefix.value_), offset_(geo_prefix.offset_) {}

  bool operator==(const GeoPrefix<CoordinateSystem, HashType>& prefix) const {
    return value_ == prefix.value_ && offset_ == prefix.offset_;
  }

  // Get the value.
  HashType value() const {
    return value_;
  }

  // Get the offset.
  uint8_t offset() const {
    return offset_;
  }

  // Test whether or not this prefix is a prefix of hash.
  bool applies_to(GeoHash<CoordinateSystem, HashType> hash) const {
    if (offset_ == (sizeof(HashType) << 3)) {
      // The C++ standard leaves bit-shifting by a value greater than the type's width undefined;
      // therefore, explicitly defining this behavior is required.
      return true;
    }
    return (hash.value() & static_cast<HashType>(0xffffffffffffffffll << offset_)) == value_;
  }

  // Test whether or not this prefix is a prefix of prefix.
  bool applies_to(const GeoPrefix<CoordinateSystem, HashType>& prefix) const {
    if (offset_ == (sizeof(HashType) << 3)) {
      // The C++ standard leaves bit-shifting by a value greater than the type's width undefined;
      // therefore, explicitly defining this behavior is required.
      return true;
    }
    return offset_ >= prefix.offset_ &&
           (prefix.value() & static_cast<HashType>(0xffffffffffffffffll << offset_)) == value_;
  }

  // Calculate the bounds for this prefix. The bounds for a prefix is the rectangle that delimits
  // the area in which all points have this prefix and out of which no points have this prefix.
  GeoRectangle<CoordinateSystem> bounds() const {
    double x_range[2];
    double y_range[2];
    CoordinateSystem::GetRanges(x_range, y_range);
    if (offset_ < (sizeof(HashType) << 3)) {
      CoordinateType x = 0;
      CoordinateType y = 0;
      typename TypedHilbert::Rotation rotations[32];
      hilbert_.unhilbert(value_, x, y, rotations);
      int i = (sizeof(HashType) << 3) - 1;
      while (i > offset_) {
        if (y & (1 << (i >> 1))) {
          y_range[0] = (y_range[0] + y_range[1]) / 2.;
        } else {
          y_range[1] = (y_range[0] + y_range[1]) / 2.;
        }
        --i;
        if (x & (1 << (i >> 1))) {
          x_range[0] = (x_range[0] + x_range[1]) / 2.;
        } else {
          x_range[1] = (x_range[0] + x_range[1]) / 2.;
        }
        --i;
      }
      if (i == offset_) {
        switch (rotations[(i >> 1)]) {
          case TypedHilbert::Up:
          case TypedHilbert::Down:
            if (x & (1 << (i >> 1))) {
              x_range[0] = (x_range[0] + x_range[1]) / 2.;
            } else {
              x_range[1] = (x_range[0] + x_range[1]) / 2.;
            }
            break;
          case TypedHilbert::Left:
          case TypedHilbert::Right:
            if (y & (1 << (i >> 1))) {
              y_range[0] = (y_range[0] + y_range[1]) / 2.;
            } else {
              y_range[1] = (y_range[0] + y_range[1]) / 2.;
            }
            break;
          default:
            throw std::runtime_error("internal error");
        }
      }
    }
    return GeoRectangle<CoordinateSystem>(x_range[0], y_range[0], x_range[1], y_range[1]);
  }

private:
  typedef Hilbert<HashType> TypedHilbert;

  TypedHilbert hilbert_;
  HashType value_;
  uint8_t offset_;

  // For pretty printing.
  friend std::ostream& operator<<(std::ostream& out,
                                  const GeoPrefix<CoordinateSystem, HashType>& prefix) {
    out << "value=" << std::bitset<(sizeof(HashType) << 3)>(prefix.value_) << " offset="
        << (int) prefix.offset_;
    return out;
  }
};

namespace std {
template <typename CoordinateSystem, typename HashType>
class hash<GeoPrefix<CoordinateSystem, HashType>> {
public:
  size_t operator()(const GeoPrefix<CoordinateSystem, HashType>& prefix) const {
    size_t result = 31;
    result = 31 * result + std::hash<HashType>()(prefix.value());
    result = 31 * result + std::hash<uint8_t>()(prefix.offset());
    return result;
  }
};
}
