// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/petsc_utils/petsc_utils.h"
#include <gtest/gtest.h>
#include <stdexcept>

using namespace opensn;

namespace
{

/// A sequential vector, destroyed with the fixture.
class ScopedVecArrayTest : public ::testing::Test
{
protected:
  void TearDown() override { OpenSnPETScCall(VecDestroy(&vec_)); }

  Vec MakeVec(PetscInt size)
  {
    OpenSnPETScCall(VecCreateSeq(PETSC_COMM_SELF, size, &vec_));
    return vec_;
  }

  /// Computes the 2-norm, which PETSc caches until the vector changes.
  void CacheNorm() const
  {
    PetscReal norm = 0.0;
    OpenSnPETScCall(VecNorm(vec_, NORM_2, &norm));
  }

  /// Whether the cached 2-norm is still valid. VecRestoreArray invalidates it.
  bool NormCached() const
  {
    PetscBool available = PETSC_FALSE;
    PetscReal norm = 0.0;
    OpenSnPETScCall(VecNormAvailable(vec_, NORM_2, &available, &norm));
    return available == PETSC_TRUE;
  }

  /// The read-lock count. PETSc tracks it only in a debug build; otherwise it is always zero.
  PetscInt ReadLocks() const
  {
    PetscInt locks = 0;
    OpenSnPETScCall(VecLockGet(vec_, &locks));
    return locks;
  }

  Vec vec_ = nullptr;
};

} // namespace

// A rank without local entries may get a null array from PETSc, which must still be restored.
TEST_F(ScopedVecArrayTest, RestoresEmptyArrayOnDestruction)
{
  MakeVec(0);
  CacheNorm();
  ASSERT_TRUE(NormCached());
  {
    const ScopedVecArray<false> checkout(vec_);
  }
  EXPECT_FALSE(NormCached());
}

TEST_F(ScopedVecArrayTest, RestoresEmptyArrayDuringUnwinding)
{
  MakeVec(0);
  CacheNorm();
  ASSERT_TRUE(NormCached());
  EXPECT_THROW(
    {
      const ScopedVecArray<false> checkout(vec_);
      throw std::runtime_error("unwind");
    },
    std::runtime_error);
  EXPECT_FALSE(NormCached());
}

TEST_F(ScopedVecArrayTest, RestoresEmptyReadArray)
{
  MakeVec(0);
  {
    const ScopedVecArray<true> checkout(vec_);
  }
  EXPECT_EQ(ReadLocks(), 0);
}

TEST_F(ScopedVecArrayTest, ExplicitRestoreHappensOnce)
{
  MakeVec(3);
  {
    ScopedVecArray<false> checkout(vec_);
    EXPECT_NE(checkout.Get(), nullptr);
    checkout.Restore();
    EXPECT_EQ(checkout.Get(), nullptr);
    // Neither a repeated Restore() nor the destructor restores again.
    CacheNorm();
    checkout.Restore();
    EXPECT_TRUE(NormCached());
  }
  EXPECT_TRUE(NormCached());
}
