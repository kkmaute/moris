# Copyright 2013-2022 Lawrence Livermore National Security, LLC and other
# Spack Project Developers. See the top-level COPYRIGHT file for details.
#
# SPDX-License-Identifier: (Apache-2.0 OR MIT)

import glob
import os

from spack_repo.builtin.build_systems.generic import Package

from spack.package import *


class Geompack(Package):
    """GEOMPACK3: Delaunay triangulation in two and three dimensions.

    MORIS uses it for the Delaunay subdivision of cells that contain vertices of
    a surface mesh (CMake option MORIS_HAVE_GEOMPACK)."""

    homepage = "https://github.com/kkmaute/geompack3d"
    git = "ssh://git@github.com/kkmaute/geompack3d"

    maintainers = ["kkmaute"]

    version("main", branch="main", preferred=True)

    depends_on("fortran", type="build")

    def install(self, spec, prefix):
        # The repository has no makefile, and its compile script calls gfortran directly.
        # Use the compiler selected by Spack. MORIS may link the library into shared
        # libraries, which requires position-independent code.
        fortran = Executable(os.environ["FC"])
        ar = which("ar", required=True)

        with working_dir("src"):
            fortran("-O3", "-fPIC", "-c", *sorted(glob.glob("*.f90")))
            ar("qcs", "libgeompack3.a", *sorted(glob.glob("*.o")))

            mkdirp(prefix.lib)
            install("libgeompack3.a", prefix.lib)

    @run_after("install")
    @on_package_attributes(run_tests=True)
    def check_install(self):
        """Check the four routines called by MORIS (spack install --test=root).

        The example program in the repository does not match the current interfaces."""
        with working_dir("spack-check", create=True):
            with open("check.f90", "w") as source:
                source.write(CHECK_PROGRAM)

            Executable(os.environ["FC"])("-o", "check", "check.f90", join_path(self.prefix.lib, "libgeompack3.a"))
            Executable("./check")()


# Triangulate the corners and one interior point of a square and of a cube. The cells
# must fill the unit area and the unit volume.
CHECK_PROGRAM = """\
program check
  implicit none
  integer, parameter :: nfcmax = 1000
  integer :: vm(9), til(3,20), tnbr(3,20), stack(100), bf(3,nfcmax), fc(7,nfcmax), ht(0:100), tet(4,200)
  integer :: ntri, nbf, nfc, nface, ntet, nht, ierr, i
  integer, external :: prime
  real(kind=8) :: x2(2,5), x3(3,9), a(3), b(3), c(3), total

  x2 = reshape([0d0,0d0, 1d0,0d0, 1d0,1d0, 0d0,1d0, 0.6d0,0.3d0], [2,5])
  vm = [(i, i=1,9)]
  call dtris2(5, 100, x2, vm, ntri, til, tnbr, stack, ierr)
  if (ierr /= 0) error stop 'dtris2 failed'
  total = 0d0
  do i = 1, ntri
    a(1:2) = x2(:,til(2,i)) - x2(:,til(1,i))
    b(1:2) = x2(:,til(3,i)) - x2(:,til(1,i))
    total = total + 0.5d0*abs(a(1)*b(2) - a(2)*b(1))
  end do
  if (ntri /= 4 .or. abs(total - 1d0) > 1d-12) error stop 'dtris2: wrong triangulation'

  do i = 1, 8
    x3(:,i) = [real(iand(i-1,1),8), real(iand((i-1)/2,1),8), real(iand((i-1)/4,1),8)]
  end do
  x3(:,9) = [0.6d0, 0.3d0, 0.4d0]
  vm = [(i, i=1,9)]
  ht = 0
  nht = prime(13)
  call dtris3(9, nht, nfcmax, nfcmax, x3, vm, nbf, nfc, nface, ntet, bf, fc, ht, ierr)
  if (ierr /= 0) error stop 'dtris3 failed'
  call tetlst(nfc, vm, fc, ntet, tet)
  total = 0d0
  do i = 1, ntet
    a = x3(:,tet(2,i)) - x3(:,tet(1,i))
    b = x3(:,tet(3,i)) - x3(:,tet(1,i))
    c = x3(:,tet(4,i)) - x3(:,tet(1,i))
    total = total + abs(a(1)*(b(2)*c(3)-b(3)*c(2)) - a(2)*(b(1)*c(3)-b(3)*c(1)) + a(3)*(b(1)*c(2)-b(2)*c(1)))/6d0
  end do
  if (abs(total - 1d0) > 1d-12) error stop 'dtris3: wrong triangulation'
  print *, 'GEOMPACK check passed:', ntri, 'triangles,', ntet, 'tetrahedra'
end program check
"""
