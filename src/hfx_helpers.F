!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Some auxiliary functions and subroutines needed for HFX calculations
!> \par History
!>      04.2008 created [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
MODULE hfx_helpers
#include "./base/base_uses.f90"
   ! DELETE-BEFORE-PULL-REQUEST: these two are only needed by the quartet recorder at the foot of
   ! this module.
   USE kinds, ONLY: dp, int_8
   USE machine, ONLY: m_flush
   IMPLICIT NONE
   PRIVATE

   PUBLIC :: count_cells_perd, &
             next_image_cell_perd, &
             hfx_libheric_idx_to_quartet_class, &
             ! DELETE-BEFORE-PULL-REQUEST: quartet recorder, used by both integral backends
             hfx_qdump_finalize, &
             hfx_qdump_image, &
             hfx_qdump_member, &
             hfx_qdump_open, &
             hfx_qdump_probe_admit, &
             hfx_qdump_probe_visit, &
             hfx_qdump_record

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'hfx_helpers'

   ! DELETE-BEFORE-PULL-REQUEST: the quartet recorder's unit, and its state. The number itself says
   ! nothing: gfortran's NEWUNIT assigns a negative one, so a sign test on qd_unit reads a connected
   ! recorder as a closed one. qd_state is 0 while nothing has been opened, 1 while connected, and
   ! -1 once finalised or once the open failed - and only state 1 accepts records.
   INTEGER :: qd_unit = -1
   INTEGER :: qd_state = 0
   ! DELETE-BEFORE-PULL-REQUEST: throwaway counters for one question - does the kernel's innermost cell
   ! loop (Q_off) ever admit a quartet outside the home cell, or only visit those cells and reject them?
   ! The pbc normalisation already puts the pair separation on its minimum image, so a translated
   ! duplicate can only be admitted if the pair cutoff exceeds a lattice period. Printed once per rank by
   ! hfx_qdump_finalize, on a "# " line the joiner and the comparator both ignore.
   INTEGER(KIND=int_8) :: qd_probe_visit = 0_int_8
   INTEGER(KIND=int_8) :: qd_probe_admit_nonhome = 0_int_8

!***

CONTAINS

! **************************************************************************************************
!> \brief - Auxiliary function for creating periodic neighbor cells
!> \param shell number of shells in each coordinate direction
!> \param perd ...
!> \return ...
!> \par History
!>      09.2007 created [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
   FUNCTION count_cells_perd(shell, perd)
      INTEGER, INTENT(IN)                                :: shell, perd(3)
      INTEGER                                            :: count_cells_perd

      INTEGER                                            :: i, j, k

      count_cells_perd = 0
      DO i = -shell*perd(1), shell*perd(1)
         DO j = -shell*perd(2), shell*perd(2)
            DO k = -shell*perd(3), shell*perd(3)
               IF ((i**2 + j**2 + k**2 == shell)) count_cells_perd = count_cells_perd + 1
            END DO
         END DO
      END DO
   END FUNCTION count_cells_perd

! **************************************************************************************************
!> \brief - Auxiliary function for creating periodic neighbor cells
!> \param m ...
!> \param perd ...
!> \par History
!>      09.2007 created [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE next_image_cell_perd(m, perd)
      INTEGER                                            :: m(3)
      INTEGER, INTENT(IN)                                :: perd(3)

      INTEGER                                            :: i, j, k, shell
      LOGICAL                                            :: found

      found = .FALSE.
      shell = SUM(m**2)
      outer: DO
         DO i = -shell*perd(1), shell*perd(1)
         DO j = -shell*perd(2), shell*perd(2)
            inner: DO k = -shell*perd(3), shell*perd(3)
               IF (.NOT. (i**2 + j**2 + k**2 == shell)) CYCLE inner
               IF (found) THEN
                  m = [i, j, k]
                  EXIT outer
               END IF
               IF (ALL(M == [i, j, k])) found = .TRUE.
            END DO inner
         END DO
         END DO
         shell = shell + 1
      END DO outer
   END SUBROUTINE next_image_cell_perd

! **************************************************************************************************
!> \brief - Decomposes a linear quartet-class index into the four angular momenta it encodes
!> \param q_idx linear index of the quartet class, in [1, (l_max+1)**4]
!> \param l_max maximum angular momentum of the basis set
!> \return the angular momenta (la, lb, lc, ld) of the quartet class
!> \par History
!>      09.2026 created [Johannes Menzel]
!> \author Johannes Menzel
! **************************************************************************************************
   PURE FUNCTION hfx_libheric_idx_to_quartet_class(q_idx, l_max)
      INTEGER, INTENT(IN)                                :: q_idx, l_max
      INTEGER, DIMENSION(4) :: hfx_libheric_idx_to_quartet_class

      hfx_libheric_idx_to_quartet_class(1) = MODULO((q_idx - 1)/((l_max + 1)**3), l_max + 1)
      hfx_libheric_idx_to_quartet_class(2) = MODULO((q_idx - 1)/((l_max + 1)**2), l_max + 1)
      hfx_libheric_idx_to_quartet_class(3) = MODULO((q_idx - 1)/((l_max + 1)**1), l_max + 1)
      hfx_libheric_idx_to_quartet_class(4) = MODULO((q_idx - 1)/((l_max + 1)**0), l_max + 1)

   END FUNCTION hfx_libheric_idx_to_quartet_class

! **************************************************************************************************
! DELETE-BEFORE-PULL-REQUEST: quartet-enumeration recorder, the comparison harness of the two HFX
! integral backends. Both are asked the same question - which primitive quartets would you evaluate?
! four_center answers it inside coulomb4, where build_pair_list_pgf has already filtered the pgf pairs
! and prepare_four_center_batch has already cut the image products; the libheric kernel answers it in
! hfx_libheric_submit_shellset_quartets, at the point where hfx_libheric_submit_peri would be called.
! One and the same cp2k.psmp (built with both -D__LIBINT and -D__LIBHERIC) runs one deck once with
! HFX_LIBRARY libint and once with libheric, and awk compares the two files key by key. See
! ~/cp2k-kb/evidence/2026-11-23-basis-verify-sweep/README.md.
!
! The atoms of a record are global particle-set indices, its sets are indices within the atom's own
! kind basis - the libheric kernel enumerates per-(kind, l) basis blocks and translates with
! hfx_libheric_basis_type%global_set, which is the numbering four_center counts in. The kinds are not
! recorded, an atom determines its kind. Atoms and sets appear in the order the implementation itself
! chose, because both backends permute the quartet for the eight-fold symmetry (swap_id in the libint
! driver, the atom pair lists in the libheric kernel) and normalising that away here would hide a
! difference in the permutation; the comparison script canonicalises, and its second pass over the
! same file also yields the permutation-invariant roll-up. count is the number of primitive quartets of
! one atom quartet and set quadruple, images included, and it is the quantity the two are asked to agree
! on. Agreeing on count is not enough for a periodic deck: two backends can evaluate as many quartets as
! each other and still evaluate different images of them, since four_center takes its images from the
! per-pgf-pair lists of build_pair_list_pgf while the libheric kernel walks sorted_cells itself. So img,
! hfx_qdump_image summed with the same weight as count, says which lattice translation each member sat
! in - count says how many, img says which. The
! pgfs cannot be a key (one record covers the whole pgf-pair product of its set quadruple) so they go
! into two sums over exactly those quartets: fp weights them per slot (hfx_qdump_member), so it also
! catches a pgf that played the wrong member of the quartet, while pgsum, the plain sum, survives the
! canonicalising pass of the comparison - one backend's (a b c d) is the other's (b a d c), same members
! in another slot order. Equal count and equal sums per key is strong evidence, not proof: distinct
! multisets can share a sum.
!
! Nothing here keeps state across calls but qd_state and the unit it names: both hook sites sit inside an
! OpenMP parallel region and several threads record concurrently, so hfx_qdump_record is a function of its
! arguments only and its single write is serialised. Records are flushed as they are written, because a run
! that dies on its way out - the guard of an unimplemented operator aborts, and an abort discards
! block-buffered output - would otherwise lose the tail of the dump. The flush, like every other test here,
! keys off qd_state, not off the sign of the unit number.
!
! Deleting the harness means deleting these five routines and everything that calls them: the hfx_qdump
! lines of src/hfx_energy_potential.F (the hooks of both backends, among them the qd_context array of
! the coulomb4 call), coulomb4's qd_context argument and prepare_four_center_batch's qd_img argument in
! src/four_center_integral_methods.F, and that argument's two hooks in
! src/four_center_integral_interface.F. It lives
! here rather than in a module of its own on purpose: a new source file would need an entry in
! src/CMakeSources.cmake and a reconfigure, for code that is thrown away.
! **************************************************************************************************

! **************************************************************************************************
!> \brief Opens the dump file of one backend, unless it has been finalised already
!> \param stem name of the dump without extension, relative to the run directory
!> \param mepos rank that is writing, appended to the stem as -pNNN and repeated in the header
!> \par History
!>      11.2026 created [Johannes Menzel]
!>      11.2026 one file per rank, since every rank would otherwise REPLACE the same file [Johannes Menzel]
!> \author Johannes Menzel
! **************************************************************************************************
   SUBROUTINE hfx_qdump_open(stem, mepos)

      CHARACTER(LEN=*), INTENT(IN) :: stem
      INTEGER, INTENT(IN)          :: mepos

      INTEGER :: iostat
      CHARACTER(LEN=256) :: dump_name

      IF (qd_state /= 0) RETURN

      ! one rank per file: with a shared name, every rank's STATUS="REPLACE" erases what the ranks before
      ! it wrote and only the last one's share of the work survives. Zero-padded so that a shell glob
      ! merges them in rank order.
      WRITE (UNIT=dump_name, FMT='(A,A,I3.3,A)') TRIM(stem), "-p", mepos, ".txt"

      OPEN (NEWUNIT=qd_unit, FILE=TRIM(dump_name), ACTION="WRITE", FORM="FORMATTED", &
            STATUS="REPLACE", IOSTAT=iostat)
      IF (iostat /= 0) THEN
         qd_state = -1
         RETURN
      END IF

      WRITE (UNIT=qd_unit, FMT="(A,I8)") "# QD v2 rank", mepos
      qd_state = 1

   END SUBROUTINE hfx_qdump_open

! **************************************************************************************************
!> \brief Freezes the recorder, so that the file holds the first call of a backend and nothing else
!> \par History
!>      11.2026 created [Johannes Menzel]
!> \author Johannes Menzel
! **************************************************************************************************
   SUBROUTINE hfx_qdump_finalize()

      IF (qd_state /= 1) RETURN

      WRITE (UNIT=qd_unit, FMT='(A,2I14)') '# PROBE Q_off cells visited / quartets admitted off-home: ', &
            qd_probe_visit, qd_probe_admit_nonhome
      WRITE (UNIT=qd_unit, FMT="(A)") "# END"
      CALL m_flush(qd_unit)
      CLOSE (UNIT=qd_unit)
      qd_state = -1

   END SUBROUTINE hfx_qdump_finalize

! DELETE-BEFORE-PULL-REQUEST: probe for the Q_off loop. visit() counts every cell the loop reached before
! its EXIT, admit_nonhome() counts only quartet-creating iterations whose cell is not the home one. The
! atomics matter: the kernel's loops run under OpenMP.
   SUBROUTINE hfx_qdump_probe_visit()

      !$OMP ATOMIC
      qd_probe_visit = qd_probe_visit + 1_int_8

   END SUBROUTINE hfx_qdump_probe_visit

   SUBROUTINE hfx_qdump_probe_admit(off_home)

      LOGICAL, INTENT(IN) :: off_home

      IF (.NOT. off_home) RETURN
      !$OMP ATOMIC
      qd_probe_admit_nonhome = qd_probe_admit_nonhome + 1_int_8

   END SUBROUTINE hfx_qdump_probe_admit

! **************************************************************************************************
!> \brief Reduces one primitive quartet to an integer that both backends compute the same way
!> \param p1 pgf index of member 1, within its own set
!> \param p2 pgf index of member 2, within its own set
!> \param p3 pgf index of member 3, within its own set
!> \param p4 pgf index of member 4, within its own set
!> \return the weighted sum of the four pgf indices
!> \par History
!>      11.2026 created [Johannes Menzel]
!> \author Johannes Menzel
! **************************************************************************************************
   PURE FUNCTION hfx_qdump_member(p1, p2, p3, p4) RESULT(fp)

      INTEGER, INTENT(IN) :: p1, p2, p3, p4

      INTEGER(KIND=int_8) :: fp

      fp = 7_int_8*INT(p1, int_8) + 11_int_8*INT(p2, int_8) + 13_int_8*INT(p3, int_8) &
           + 17_int_8*INT(p4, int_8)

   END FUNCTION hfx_qdump_member

! **************************************************************************************************
!> \brief Reduces the four centres of one primitive quartet to two integers that say which image cell
!>     each member sits in, which is what the two backends can state about a quartet in common
!> \param h_inv inverse of the cell matrix, cartesian to fractional
!> \param centers the four member positions, one per column, in the slot order of the record
!> \return img(1) slot-weighted, img(2) plain. One backend reaches a quartet through its own image
!>     lists and the other through cell offsets of the two pairs, so their positions agree only up to
!>     the route taken; the cell each member belongs to is the same quantity by either route.
!> \par History
!>      11.2026 created [Johannes Menzel]
!> \author Johannes Menzel
! **************************************************************************************************
   PURE FUNCTION hfx_qdump_image(h_inv, centers) RESULT(img)

      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN) :: h_inv
      REAL(KIND=dp), DIMENSION(3, 4), INTENT(IN) :: centers

      INTEGER(KIND=int_8), DIMENSION(2) :: img

      INTEGER(KIND=int_8), DIMENSION(4) :: q

      REAL(KIND=dp), DIMENSION(3) :: f

      INTEGER(KIND=int_8), DIMENSION(3) :: d, n

      INTEGER :: m

      ! Which lattice translation a member sits in, in fractional coordinates. FLOOR and not NINT: a
      ! member at fractional (0.7, 0, 0) belongs to cell 0, however near the next one it sits. The
      ! tolerance is what makes the two sides comparable at all: each arrives at the position through
      ! its own sums of lattice vectors, so they differ by ulps, and an atom sitting on a cell corner
      ! has a fractional coordinate that is a whole number to within those ulps - FLOOR alone would
      ! put one backend in this cell and the other in the next. A whole cell is 1.0, so 1e-6 cannot
      ! merge two distinct images.
      !
      ! The three axes then become one positive integer, base 256, with a sign bit per axis (2|n| plus
      ! 1 for negative), which is worth the arithmetic: an image set is symmetric under inversion, so a
      ! *signed* code such as 3a+5b+7c cancels when summed over the quartets of an atom quartet, and the
      ! sum stops depending on the thing it is supposed to measure. Measured, not assumed - with the
      ! signed version, doubling the pair-translation cell in the label left every record byte-identical
      ! on four periodic decks while a counter at the same site reported 2.8e6 of 3.3e6 quartets admitted
      ! outside the home cell. A code that never goes negative cannot cancel. |index| <= 127 per axis
      ! before digits start colliding, which is far past any image shell count CP2K uses.
      DO m = 1, 4
         f = MATMUL(h_inv, centers(:, m)) + 1.0E-6_dp
         n = FLOOR(f)
         d = 2_int_8*ABS(n) + MERGE(1_int_8, 0_int_8, n < 0)
         q(m) = 1_int_8 + (d(1)*256_int_8 + d(2))*256_int_8 + d(3)
      END DO

      ! slot weights afterwards, so that in img(1) the two pairs cannot trade places unnoticed;
      ! img(2) drops the slots and is what the permutation-invariant comparison can use.
      img(1) = 7_int_8*q(1) + 11_int_8*q(2) + 13_int_8*q(3) + 17_int_8*q(4)
      img(2) = SUM(q)

   END FUNCTION hfx_qdump_image

! **************************************************************************************************
!> \brief Writes one record, QD then four atoms, four sets, count and four sums
!> \param quartet the four atom indices, in the order the implementation chose them
!> \param sets the four set indices within their own kind's basis, matching quartet
!> \param count number of primitive quartets the record stands for, images included, and - on the libint
!>     side - counted once per shell combination that backend evaluates inside a single call
!> \param fp hfx_qdump_member summed over those quartets, sensitive to which slot a pgf played
!> \param pgsum plain sum of the four pgf indices over those quartets, invariant to the permutation
!> \param img hfx_qdump_image summed over the same quartets and with the same weight as count: img(1)
!>     keeps the slots, img(2) does not. Says which image cell each member sat in, which is what the
!>     two backends can state about a quartet in common.
!> \par History
!>      11.2026 created [Johannes Menzel]
!> \author Johannes Menzel
! **************************************************************************************************
   SUBROUTINE hfx_qdump_record(quartet, sets, count, fp, pgsum, img)

      INTEGER, DIMENSION(4), INTENT(IN)             :: quartet, sets
      INTEGER(KIND=int_8), DIMENSION(2), INTENT(IN) :: img
      INTEGER(KIND=int_8), INTENT(IN)               :: count, fp, pgsum

      IF (qd_state /= 1 .OR. count == 0_int_8) RETURN

      !$OMP CRITICAL (hfx_qdump_io)
      WRITE (UNIT=qd_unit, FMT="(A,8I6,1X,I21,1X,I21,1X,I21,1X,I21,1X,I21)") "QD", quartet, sets, &
         count, fp, pgsum, img
      CALL m_flush(qd_unit)
      !$OMP END CRITICAL (hfx_qdump_io)

   END SUBROUTINE hfx_qdump_record

! **************************************************************************************************

END MODULE hfx_helpers
