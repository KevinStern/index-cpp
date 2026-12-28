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

#include "test.h"

#include "geoprimitives.h"

typedef GeoPoint<GeoDegreeCoordinateSystem> AnchoredGeoPoint;
typedef GeoRectangle<GeoDegreeCoordinateSystem> AnchoredGeoRectangle;

namespace {
template <typename HashType>
void GeoHashUnhashTestHelper() {
  GeoHasher<HashType> hasher;
  AnchoredGeoPoint p, q;
  p = AnchoredGeoPoint(0, 0);
  q = hasher.unhash(hasher.hash(p));
  ASSERT_EQ(p.x(), q.x(), 0.000000001);
  ASSERT_EQ(p.y(), q.y(), 0.000000001);

  p = AnchoredGeoPoint(90, 90);
  q = hasher.unhash(hasher.hash(p));
  ASSERT_EQ(p.x(), q.x(), 0.000000001);
  ASSERT_EQ(p.y(), q.y(), 0.000000001);

  p = AnchoredGeoPoint(-90, 90);
  q = hasher.unhash(hasher.hash(p));
  ASSERT_EQ(p.x(), q.x(), 0.000000001);
  ASSERT_EQ(p.y(), q.y(), 0.000000001);

  p = AnchoredGeoPoint(90, -90);
  q = hasher.unhash(hasher.hash(p));
  ASSERT_EQ(p.x(), q.x(), 0.000000001);
  ASSERT_EQ(p.y(), q.y(), 0.000000001);

  p = AnchoredGeoPoint(-90, -90);
  q = hasher.unhash(hasher.hash(p));
  ASSERT_EQ(p.x(), q.x(), 0.000000001);
  ASSERT_EQ(p.y(), q.y(), 0.000000001);
}
}

TEST(GeoHashUnhash) {
  GeoHashUnhashTestHelper<uint64_t>();
  GeoHashUnhashTestHelper<uint32_t>();
  GeoHashUnhashTestHelper<uint16_t>();
}

namespace {
template <typename HashType>
void GeoPrefixJointPrefixTestHelper() {
  typedef GeoPrefix<GeoDegreeCoordinateSystem, HashType> AnchoredGeoPrefix;
  ASSERT_EQ(AnchoredGeoPrefix(8, 3), AnchoredGeoPrefix::joint_prefix(8, 12));
  ASSERT_EQ(AnchoredGeoPrefix(0, (sizeof(HashType) << 3)),
            AnchoredGeoPrefix::joint_prefix(0, 1ll << ((sizeof(HashType) << 3) - 1)));
  ASSERT_EQ(AnchoredGeoPrefix(0, 0), AnchoredGeoPrefix::joint_prefix(0, 0));
  ASSERT_EQ(AnchoredGeoPrefix(8, 0), AnchoredGeoPrefix::joint_prefix(8, 8));
  HashType all_ones = static_cast<HashType>(~HashType(0));
  ASSERT_EQ(AnchoredGeoPrefix(all_ones, 0), AnchoredGeoPrefix::joint_prefix(all_ones, all_ones));
  for (size_t i = 8; i < 16; ++i) {
    ASSERT_TRUE(AnchoredGeoPrefix(8, 3).applies_to(i));
  }
  ASSERT_FALSE(AnchoredGeoPrefix(8, 3).applies_to(16));
  ASSERT_TRUE(AnchoredGeoPrefix(0, (sizeof(HashType) << 3)).applies_to(16));
}
}

TEST(GeoPrefixJointPrefix) {
  GeoPrefixJointPrefixTestHelper<uint64_t>();
  GeoPrefixJointPrefixTestHelper<uint32_t>();
  GeoPrefixJointPrefixTestHelper<uint16_t>();
}

namespace {
template <typename HashType>
void HilbertTestHelper() {
  Hilbert<HashType> hilbert;
  // |  0 |  1 | 14 | 15 |
  //  -------------------
  // |  3 |  2 | 13 | 12 |
  //  -------------------
  // |  4 |  7 |  8 | 11 |
  //  -------------------
  // |  5 |  6 |  9 | 10 |
  HashType mask = 0;
  mask = ~mask;
  ASSERT_EQ(0u, hilbert.hilbert(0x0, (0xffffffff & mask)));
  ASSERT_EQ(1u, hilbert.hilbert(0x1, (0xffffffff & mask)));
  ASSERT_EQ(2u, hilbert.hilbert(0x1, (0xfffffffe & mask)));
  ASSERT_EQ(3u, hilbert.hilbert(0x0, (0xfffffffe & mask)));
  ASSERT_EQ(4u, hilbert.hilbert(0x0, (0xfffffffd & mask)));
  ASSERT_EQ(5u, hilbert.hilbert(0x0, (0xfffffffc & mask)));
  ASSERT_EQ(6u, hilbert.hilbert(0x1, (0xfffffffc & mask)));
  ASSERT_EQ(7u, hilbert.hilbert(0x1, (0xfffffffd & mask)));
  ASSERT_EQ(8u, hilbert.hilbert(0x2, (0xfffffffd & mask)));
  ASSERT_EQ(9u, hilbert.hilbert(0x2, (0xfffffffc & mask)));
  ASSERT_EQ(10u, hilbert.hilbert(0x3, (0xfffffffc & mask)));
  ASSERT_EQ(11u, hilbert.hilbert(0x3, (0xfffffffd & mask)));
  ASSERT_EQ(12u, hilbert.hilbert(0x3, (0xfffffffe & mask)));
  ASSERT_EQ(13u, hilbert.hilbert(0x2, (0xfffffffe & mask)));
  ASSERT_EQ(14u, hilbert.hilbert(0x2, (0xffffffff & mask)));
  ASSERT_EQ(15u, hilbert.hilbert(0x3, (0xffffffff & mask)));
}
}

TEST(Hilbert) {
HilbertTestHelper<uint64_t>();
HilbertTestHelper<uint32_t>();
HilbertTestHelper<uint16_t>();
}

namespace {
template <typename HashType>
void UnHilbertTestHelper() {
  typedef typename HashTypeInterpreter<HashType>::CoordinateType CoordinateType;

  Hilbert<HashType> hilbert;
  CoordinateType mask = 0;
  mask = ~mask;
  // Try out a bunch of points.
  for (CoordinateType i = (0x0 & mask); i < (0x000000ff & mask); ++i) {
    for (CoordinateType j = (0x0 & mask); j < (0x000000ff & mask); ++j) {
      CoordinateType x, y;
      hilbert.unhilbert(hilbert.hilbert(i, j), x, y);
      ASSERT_EQ(i, x);
      ASSERT_EQ(j, y);
    }
  }
  // Try out a bunch more points.
  for (CoordinateType i = (0x0 & mask); i < (0x000000ff & mask); ++i) {
    for (CoordinateType j = (0xffffff00 & mask); j < (0xffffffff & mask); ++j) {
      CoordinateType x, y;
      hilbert.unhilbert(hilbert.hilbert(i, j), x, y);
      ASSERT_EQ(i, x);
      ASSERT_EQ(j, y);
    }
  }
  // Even more ...
  for (CoordinateType i = (0xffffff00 & mask); i < (0xffffffff & mask); ++i) {
    for (CoordinateType j = (0x0 & mask); j < (0x000000ff & mask); ++j) {
      CoordinateType x, y;
      hilbert.unhilbert(hilbert.hilbert(i, j), x, y);
      ASSERT_EQ(i, x);
      ASSERT_EQ(j, y);
    }
  }
  // This is it, really ...
  for (CoordinateType i = (0xffffff00 & mask); i < (0xffffffff & mask); ++i) {
    for (CoordinateType j = (0xffffff00 & mask); j < (0xffffffff & mask); ++j) {
      CoordinateType x, y;
      hilbert.unhilbert(hilbert.hilbert(i, j), x, y);
      ASSERT_EQ(i, x);
      ASSERT_EQ(j, y);
    }
  }
}
}

TEST(UnHilbert) {
  UnHilbertTestHelper<uint64_t>();
  UnHilbertTestHelper<uint32_t>();
  UnHilbertTestHelper<uint16_t>();
}

namespace {
template <typename HashType>
void HilbertRotationsTestHelper() {
  typedef typename HashTypeInterpreter<HashType>::CoordinateType CoordinateType;
  const size_t kCoordBits = sizeof(CoordinateType) << 3;

  Hilbert<HashType> hilbert;
  CoordinateType max_coord = static_cast<CoordinateType>(~CoordinateType(0));
  const CoordinateType samples[] = {
    0,
    1,
    2,
    3,
    static_cast<CoordinateType>(max_coord >> 1),
    static_cast<CoordinateType>(max_coord - 1),
    max_coord
  };
  const size_t n = sizeof(samples) / sizeof(samples[0]);

  for (size_t si = 0; si < n; ++si) {
    for (size_t sj = 0; sj < n; ++sj) {
      CoordinateType x = samples[si];
      CoordinateType y = samples[sj];
      typename Hilbert<HashType>::Rotation enc_rots[kCoordBits];
      typename Hilbert<HashType>::Rotation dec_rots[kCoordBits];

      HashType d_fast = hilbert.hilbert(x, y);
      HashType d_null = hilbert.hilbert(x, y, nullptr);
      HashType d_rot = hilbert.hilbert(x, y, enc_rots);
      ASSERT_EQ(d_fast, d_null);
      ASSERT_EQ(d_fast, d_rot);

      CoordinateType rx = 0, ry = 0;
      hilbert.unhilbert(d_rot, rx, ry, nullptr);
      ASSERT_EQ(x, rx);
      ASSERT_EQ(y, ry);

      rx = 0;
      ry = 0;
      hilbert.unhilbert(d_rot, rx, ry, dec_rots);
      ASSERT_EQ(x, rx);
      ASSERT_EQ(y, ry);

      for (size_t b = 0; b < kCoordBits; ++b) {
        ASSERT_EQ(enc_rots[b], dec_rots[b]);
      }
    }
  }
}
}

TEST(HilbertRotations) {
  HilbertRotationsTestHelper<uint64_t>();
  HilbertRotationsTestHelper<uint32_t>();
  HilbertRotationsTestHelper<uint16_t>();
}
