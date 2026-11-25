!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Routines to calculate HFX energy and potential
!> \par History
!>      11.2006 created [Manuel Guidon]
!>      10.2025 added libGint interface [M Puligheddu]
!> \author Manuel Guidon
! **************************************************************************************************
MODULE hfx_energy_potential
   USE r12_fundamentals, ONLY: r12_fundamentals_init
   USE admm_types, ONLY: get_admm_env
   USE atomic_kind_types, ONLY: atomic_kind_type, &
                                get_atomic_kind_set
   USE bibliography, ONLY: cite_reference, &
                           guidon2008, &
                           guidon2009
   USE cell_types, ONLY: cell_type, &
                         pbc
   USE cp_control_types, ONLY: dft_control_type
   USE cp_files, ONLY: close_file, &
                       open_file
   USE cp_log_handling, ONLY: cp_get_default_logger, &
                              cp_logger_type
   USE cp_output_handling, ONLY: cp_p_file, &
                                 cp_print_key_finished_output, &
                                 cp_print_key_should_output, &
                                 cp_print_key_unit_nr
   USE message_passing, ONLY: mp_para_env_type, &
                              mp_win_type
   USE cp_dbcsr_api, ONLY: dbcsr_copy, &
                           dbcsr_get_matrix_type, &
                           dbcsr_p_type, &
                           dbcsr_type_antisymmetric, &
                           dbcsr_dot_threadsafe
   USE four_center_integral_methods, ONLY: coulomb4
   USE hfx_communication, ONLY: distribute_ks_matrix, &
                                get_atomic_block_maps, &
                                get_full_density
   USE hfx_compression_methods, ONLY: hfx_add_mult_cache_elements, &
                                      hfx_add_single_cache_element, &
                                      hfx_decompress_first_cache, &
                                      hfx_flush_last_cache, &
                                      hfx_get_mult_cache_elements, &
                                      hfx_get_single_cache_element, &
                                      hfx_reset_cache_and_container
   USE hfx_contract_block, ONLY: contract_block
   USE hfx_helpers, ONLY: hfx_libheric_idx_to_quartet_class, &
                          hfx_qdump_finalize, &
                          hfx_qdump_image, &
                          hfx_qdump_member, &
                          hfx_qdump_open, &
                          hfx_qdump_probe_admit, &
                          hfx_qdump_probe_visit, &
                          hfx_qdump_record
   USE hfx_libheric_wrapper, ONLY: hfx_libheric_acc_device, &
                                   hfx_libheric_acc_kind, &
                                   hfx_libheric_accelerator_context, &
                                   hfx_libheric_atom_quartet, &
                                   hfx_libheric_create_accelerator_contexts, &
                                   hfx_libheric_finish_quartet_class, &
                                   hfx_libheric_free_accelerator_contexts, &
                                   hfx_libheric_get_next_staged_atom_quartet, &
                                   hfx_libheric_initialize, &
                                   hfx_libheric_is_functional, &
                                   hfx_libheric_prefetch_cached_atom_quartet, &
                                   hfx_libheric_query_accelerator_devices, &
                                   hfx_libheric_set_atom_ids, &
                                   hfx_libheric_set_B_offset, &
                                   hfx_libheric_set_D_offset, &
                                   hfx_libheric_set_exponent_ids, &
                                   hfx_libheric_set_potential_operator, &
                                   hfx_libheric_set_Q_offset, &
                                   hfx_libheric_set_quartet_class, &
                                   hfx_libheric_set_set_ids, &
                                   hfx_libheric_set_shell_ids, &
                                   hfx_libheric_submit_peri
   USE hfx_load_balance_methods, ONLY: collect_load_balance_info, &
                                       hfx_load_balance, &
                                       hfx_update_load_balance
   USE hfx_pair_list_methods, ONLY: build_atomic_pair_list, &
                                    build_pair_list, &
                                    hfx_libheric_atom_pair_list_type, &
                                    hfx_libheric_atom_pair_type, &
                                    hfx_libheric_build_atom_pair_lists, &
                                    hfx_libheric_build_pgf_pair_list, &
                                    hfx_libheric_free_atom_pair_lists, &
                                    hfx_libheric_pgf_pair_list_type, &
                                    hfx_libheric_pgf_pair_type
   USE hfx_screening_methods, ONLY: calc_pair_dist_radii, &
                                    calc_screening_functions, &
                                    update_pmax_mat
   USE hfx_types, ONLY: &
      alloc_containers, dealloc_containers, hfx_basis_info_type, hfx_basis_type, hfx_cache_type, &
      hfx_cell_type, hfx_container_type, hfx_create_neighbor_cells, hfx_distribution, &
      hfx_general_type, hfx_init_container, hfx_libheric_basis_type, hfx_libheric_cell_type, &
      hfx_libheric_create_basis_types, hfx_libheric_free_basis_types, &
      hfx_libheric_sorted_cells_from_hfx_cells, &
      hfx_load_balance_type, hfx_memory_type, hfx_p_kind, hfx_pgf_list, hfx_potential_type, &
      hfx_reset_memory_usage_counter, hfx_screen_coeff_type, hfx_screening_type, &
      hfx_task_list_type, hfx_type, log_zero, pair_list_type, pair_set_list_type

   USE input_constants, ONLY: do_potential_mix_cl_trunc, &
                              do_potential_truncated, &
                              do_potential_short, &
                              do_potential_coulomb, &
                              hfx_do_eval_energy, &
                              hfx_library_is_libint, hfx_library_is_libGint, hfx_library_is_both, hfx_library_is_libheric

   USE input_section_types, ONLY: section_vals_type
   USE kinds, ONLY: default_string_length, &
                    dp, &
                    int_8
   USE kpoint_types, ONLY: get_kpoint_info, &
                           kpoint_type
   USE machine, ONLY: m_flush, &
                      m_memory, &
                      m_walltime
   USE mathconstants, ONLY: fac
   USE orbital_pointers, ONLY: nco, &
                               ncoset, &
                               nso
   USE particle_types, ONLY: particle_type
   USE qs_environment_types, ONLY: get_qs_env, &
                                   qs_environment_type
   USE qs_ks_types, ONLY: get_ks_env, &
                          qs_ks_env_type
   USE util, ONLY: sort
   use, intrinsic :: iso_c_binding, only: c_ptr

   use cp2k_info, only: cp2k_flags
   use offload_api, only: offload_get_chosen_device, offload_set_chosen_device, offload_activate_chosen_device
   use libGint_wrapper, only: cp_libGint_init, libGint_update_env, libGint_set_density, libGint_coulomb4, &
                              libGint_update_fock_matrix, libGint_get_fock_matrix

!$ USE OMP_LIB, ONLY: omp_get_max_threads, omp_get_thread_num, omp_get_num_threads

#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: hfx_libheric_integrate_four_center, integrate_four_center

   CHARACTER(len=*), PARAMETER, PRIVATE :: moduleN = 'hfx_energy_potential'

!***

CONTAINS

! **************************************************************************************************
!> \brief computes four center integrals for a full basis set and updates the
!>      Kohn-Sham-Matrix and energy. Uses all 8 eri symmetries
!> \param qs_env ...
!> \param x_data ...
!> \param ks_matrix ...
!> \param ehfx energy calculated with the updated HFX matrix
!> \param rho_ao density matrix in ao basis
!> \param hfx_section input_section HFX
!> \param para_env ...
!> \param geometry_did_change flag that indicates we have to recalc integrals
!> \param irep Index for the HFX replica
!> \param distribute_fock_matrix Flag that indicates whether to communicate the
!>        new fock matrix or not
!> \param ispin ...
!> \par History
!>      06.2007 created [Manuel Guidon]
!>      08.2007 optimized load balance [Manuel Guidon]
!>      09.2007 new parallelization [Manuel Guidon]
!>      02.2009 completely rewritten screening part [Manuel Guidon]
!>      12.2017 major bug fix. removed wrong cycle that was caussing segfault.
!>              see https://groups.google.com/forum/#!topic/cp2k/pc6B14XOALY
!>              [Tobias Binninger + Valery Weber]
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE integrate_four_center(qs_env, x_data, ks_matrix, ehfx, rho_ao, hfx_section, para_env, &
                                    geometry_did_change, irep, distribute_fock_matrix, &
                                    ispin, nspins)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_type), DIMENSION(:, :), POINTER           :: x_data
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: ks_matrix
      REAL(KIND=dp), INTENT(OUT)                         :: ehfx
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao
      TYPE(section_vals_type), POINTER                   :: hfx_section
      TYPE(mp_para_env_type), POINTER                    :: para_env
      LOGICAL                                            :: geometry_did_change
      INTEGER                                            :: irep
      LOGICAL, INTENT(IN)                                :: distribute_fock_matrix
      INTEGER, INTENT(IN)                                :: ispin
      INTEGER, INTENT(IN), OPTIONAL                      :: nspins

      CHARACTER(LEN=*), PARAMETER :: routineN = 'integrate_four_center'

      CHARACTER(len=default_string_length)               :: eps_scaling_str, eps_schwarz_min_str
      INTEGER :: act_atomic_block_offset, act_set_offset, atomic_offset_ac, atomic_offset_ad, &
                 atomic_offset_bc, atomic_offset_bd, bin, bits_max_val, buffer_left, buffer_size, &
                 buffer_start, cache_size, current_counter, handle, handle_bin, handle_dist_ks, &
                 handle_getP, handle_load, handle_main, i, inla, nla, i_list_ij, i_list_kl, i_set_list_ij, &
                 i_set_list_ij_start, i_set_list_ij_stop, i_set_list_kl, i_set_list_kl_start, &
                 i_set_list_kl_stop, i_thread, iatom, iatom_block, iatom_end, iatom_start, ikind, img, &
                 iset, iw, j, jatom, jatom_block, jatom_end, jatom_start, jkind, jset, katom, katom_block, &
                 katom_end
      INTEGER :: katom_start, kind_kind_idx, kkind, kset, l_max, latom, latom_block, latom_end, &
                 latom_start, lkind, lset, ma, max_am, max_pgf, max_set, mb, my_bin_id, my_bin_size, &
                 my_thread_id, n_threads, natom, nbits, ncob, ncos_max, nints, nkimages, nkind, nneighbors, &
                 nseta, nsetb, nsgf_max, my_nspins, pa, sgfb, shm_task_counter, shm_total_bins, sphi_a_u1, &
                 sphi_a_u2, sphi_a_u3, sphi_b_u1, sphi_b_u2, sphi_b_u3, sphi_c_u1, sphi_c_u2, sphi_c_u3, &
                 sphi_d_u1, sphi_d_u2, sphi_d_u3, swap_id, tmp_i4
      INTEGER(int_8) :: atom_block, counter, estimate_to_store_int, max_val_memory, &
                        mb_size_buffers, mb_size_f, mb_size_p, mem_compression_counter, &
                        mem_compression_counter_disk, mem_eris, mem_eris_disk, mem_max_val, memsize_after, &
                        memsize_before, my_current_counter, my_istart, n_processes, nblocks, ncpu, neris_disk, &
                        neris_incore, neris_onthefly, neris_tmp, neris_total, nprim_ints, &
                        shm_mem_compression_counter, shm_neris_disk, shm_neris_incore, shm_neris_onthefly, &
                        shm_neris_total, shm_nprim_ints, shm_stor_count_int_disk, shm_stor_count_max_val, &
                        shm_storage_counter_integrals, stor_count_int_disk
      INTEGER(int_8) :: stor_count_max_val, storage_counter_integrals, subtr_size_mb, tmp_block, tmp_i8(8)
      INTEGER(int_8), ALLOCATABLE, DIMENSION(:)          :: tmp_task_list_cost
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: kind_of, last_sgf_global, nimages, &
                                                            tmp_index, first_set_of_atom
      INTEGER, DIMENSION(:), POINTER :: la_max, la_min, lb_max, lb_min, lc_max, lc_min, ld_max, &
                                        ld_min, npgfa, npgfb, npgfc, npgfd, nsgfa, nsgfb, nsgfc, nsgfd, shm_block_offset
      INTEGER, DIMENSION(:, :), POINTER :: first_sgfb, nsgfl_a, nsgfl_b, nsgfl_c, nsgfl_d, &
                                           offset_ac_set, offset_ad_set, offset_bc_set, offset_bd_set, shm_atomic_block_offset
      INTEGER, DIMENSION(:, :), POINTER, SAVE            :: shm_is_assoc_atomic_block
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      INTEGER, DIMENSION(:, :, :, :), POINTER            :: shm_set_offset
      INTEGER, SAVE                                      :: shm_number_of_p_entries
      LOGICAL :: bins_left, buffer_overflow, do_disk_storage, do_dynamic_load_balancing, do_it, &
                 do_kpoints, do_p_screening, do_periodic, do_print_load_balance_info, is_anti_symmetric, &
                 ks_fully_occ, my_geo_change, treat_lsd_in_core, use_disk_storage
      LOGICAL, DIMENSION(:, :), POINTER                  :: shm_atomic_pair_list
      REAL(dp) :: afac, bintime_start, bintime_stop, cartesian_estimate, compression_factor, &
                  compression_factor_disk, ene_x_aa, ene_x_aa_diag, ene_x_bb, ene_x_bb_diag, eps_schwarz, &
                  eps_storage, etmp, fac, hf_fraction, ln_10, log10_eps_schwarz, log10_pmax, &
                  max_contraction_val, max_val1, max_val2, max_val2_set, pmax_atom, pmax_blocks, &
                  pmax_entry, ra(3), rab2, rb(3), rc(3), rcd2, rd(3), screen_kind_ij, screen_kind_kl, &
                  spherical_estimate, symm_fac
      REAL(dp), ALLOCATABLE, DIMENSION(:) :: ee_buffer1, ee_buffer2, ee_primitives_tmp, ee_work2, &
                                         kac_buf, kad_buf, kbc_buf, kbd_buf, pac_buf, pad_buf, pbc_buf, pbd_buf, primitive_integrals

      REAL(dp), DIMENSION(:, :), POINTER :: full_density_alpha, full_density_beta, full_ks_alpha, &
                                            full_ks_beta, max_contraction, ptr_p_1, ptr_p_2, ptr_p_3, ptr_p_4, shm_pmax_atom, &
                                            shm_pmax_block, sphi_b, zeta, zetb, zetc, zetd, &
                                            full_ks_alpha_from_gpu, full_ks_beta_from_gpu
      REAL(dp), DIMENSION(:, :, :), POINTER              :: sphi_a_ext_set, sphi_b_ext_set, &
                                                            sphi_c_ext_set, sphi_d_ext_set
      REAL(dp), DIMENSION(:, :, :, :), POINTER           :: sphi_a_ext, sphi_b_ext, sphi_c_ext, &
                                                            sphi_d_ext
      REAL(dp), DIMENSION(:, :, :), POINTER             :: gcc
      REAL(KIND=dp)                                      :: coeffs_kind_max0
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_ks_aux_fit_hfx
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(hfx_basis_info_type), POINTER                 :: basis_info
      TYPE(hfx_basis_type), DIMENSION(:), POINTER        :: basis_parameter
      TYPE(hfx_cache_type), DIMENSION(:), POINTER        :: integral_caches, integral_caches_disk
      TYPE(hfx_cache_type), POINTER                      :: maxval_cache, maxval_cache_disk
      TYPE(hfx_container_type), DIMENSION(:), POINTER    :: integral_containers, &
                                                            integral_containers_disk
      TYPE(hfx_container_type), POINTER                  :: maxval_container, maxval_container_disk
      TYPE(hfx_distribution), POINTER                    :: distribution_energy
      TYPE(hfx_general_type)                             :: general_parameter
      TYPE(hfx_load_balance_type), POINTER               :: load_balance_parameter
      TYPE(hfx_memory_type), POINTER                     :: memory_parameter
      TYPE(hfx_p_kind), DIMENSION(:), POINTER            :: shm_initial_p
      TYPE(hfx_pgf_list), ALLOCATABLE, DIMENSION(:)      :: pgf_list_ij, pgf_list_kl
      TYPE(hfx_potential_type)                           :: potential_parameter
      TYPE(hfx_screen_coeff_type), DIMENSION(:, :), &
         POINTER                                         :: screen_coeffs_kind, tmp_R_1, tmp_R_2, &
                                                            tmp_screen_pgf1, tmp_screen_pgf2
      TYPE(hfx_screen_coeff_type), &
         DIMENSION(:, :, :, :), POINTER                  :: screen_coeffs_set
      TYPE(hfx_screen_coeff_type), &
         DIMENSION(:, :, :, :, :, :), POINTER            :: radii_pgf, screen_coeffs_pgf
      TYPE(hfx_screening_type)                           :: screening_parameter
      TYPE(hfx_task_list_type), DIMENSION(:), POINTER    :: shm_task_list, tmp_task_list
      TYPE(hfx_type), POINTER                            :: actual_x_data, shm_master_x_data
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(pair_list_type)                               :: list_ij, list_kl
      TYPE(pair_set_list_type), ALLOCATABLE, &
         DIMENSION(:)                                    :: set_list_ij, set_list_kl
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_ks_env_type), POINTER                      :: ks_env

      logical :: screened
      real(dp) :: max_abs_delta_KS
      integer :: iatom_set, jatom_set, katom_set, latom_set, shared_dev
      logical :: use_libint, use_libgint, use_only_alpha_spin
      logical :: cp2k_was_compiled_with_cuda_offload, cp2k_was_compiled_with_libint
      logical :: cp2k_was_compiled_with_libGint

      NULLIFY (dft_control, matrix_ks_aux_fit_hfx)

      CALL timeset(routineN, handle)

      CALL cite_reference(Guidon2008)
      CALL cite_reference(Guidon2009)

      ehfx = 0.0_dp

      ! This is not very clean, but effective. ispin can only be 2 if we do the beta spin part in core
      my_geo_change = geometry_did_change
      IF (ispin == 2) my_geo_change = .FALSE.

      logger => cp_get_default_logger()

      is_anti_symmetric = dbcsr_get_matrix_type(rho_ao(1, 1)%matrix) == dbcsr_type_antisymmetric

      iw = -1

      ! DELETE-BEFORE-PULL-REQUEST: quartet recorder, opened here (outside the parallel region) and
      ! frozen after the first call. Run the same deck with HFX_LIBRARY libint and with libheric and
      ! one file per rank: merge the -pNNN files of each side before comparing.
      CALL hfx_qdump_open("qdump-libint", para_env%mepos)

      IF (my_geo_change) THEN
         CALL m_memory(memsize_before)
         CALL para_env%max(memsize_before)
         iw = cp_print_key_unit_nr(logger, hfx_section, "HF_INFO", &
                                   extension=".scfLog")
         IF (iw > 0) THEN
            WRITE (UNIT=iw, FMT="(/,(T3,A,T60,I21))") &
               "HFX_MEM_INFO| Est. max. program size before HFX [MiB]:", memsize_before/(1024*1024)
            CALL m_flush(iw)
         END IF
         CALL cp_print_key_finished_output(iw, logger, hfx_section, &
                                           "HF_INFO")
      END IF

      CALL get_qs_env(qs_env=qs_env, atomic_kind_set=atomic_kind_set, cell=cell)

      NULLIFY (cell_to_index)
      CALL get_qs_env(qs_env=qs_env, do_kpoints=do_kpoints)
      IF (do_kpoints) THEN
         CALL get_qs_env(qs_env=qs_env, ks_env=ks_env)
         CALL get_ks_env(ks_env=ks_env, kpoints=kpoints)
         CALL get_kpoint_info(kpoint=kpoints, cell_to_index=cell_to_index)
      END IF

      !! Calculate l_max used in fgamma , because init_md_ftable is definitely not thread safe
      nkind = SIZE(atomic_kind_set, 1)
      l_max = 0
      DO ikind = 1, nkind
         l_max = MAX(l_max, MAXVAL(x_data(1, 1)%basis_parameter(ikind)%lmax))
      END DO
      l_max = 4*l_max
      CALL r12_fundamentals_init(l_max, x_data(1, 1)%potential_parameter, para_env)

      n_threads = 1
!$    n_threads = omp_get_max_threads()

      ! This initialization is needed to prevent a segmentation fault. The correct assigment is done below
      my_nspins = 0
      IF (PRESENT(nspins)) my_nspins = nspins

      shm_neris_total = 0
      shm_nprim_ints = 0
      shm_neris_onthefly = 0
      shm_storage_counter_integrals = 0
      shm_stor_count_int_disk = 0
      shm_neris_incore = 0
      shm_neris_disk = 0
      shm_stor_count_max_val = 0

!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(qs_env,&
!$OMP                                  x_data,&
!$OMP                                  ks_matrix,&
!$OMP                                  ehfx,&
!$OMP                                  rho_ao,&
!$OMP                                  matrix_ks_aux_fit_hfx,&
!$OMP                                  hfx_section,&
!$OMP                                  para_env,&
!$OMP                                  my_geo_change,&
!$OMP                                  irep,&
!$OMP                                  distribute_fock_matrix,&
!$OMP                                  cell_to_index,&
!$OMP                                  ncoset,&
!$OMP                                  nso,&
!$OMP                                  nco,&
!$OMP                                  full_ks_alpha,&
!$OMP                                  full_ks_alpha_from_gpu,&
!$OMP                                  full_ks_beta_from_gpu,&
!$OMP                                  full_ks_beta,&
!$OMP                                  n_threads,&
!$OMP                                  full_density_alpha,&
!$OMP                                  full_density_beta,&
!$OMP                                  shm_initial_p,&
!$OMP                                  shm_is_assoc_atomic_block,&
!$OMP                                  shm_number_of_p_entries,&
!$OMP                                  shm_neris_total,&
!$OMP                                  shm_neris_onthefly,&
!$OMP                                  shm_storage_counter_integrals,&
!$OMP                                  shm_stor_count_int_disk,&
!$OMP                                  shm_neris_incore,&
!$OMP                                  shm_neris_disk,&
!$OMP                                  shm_nprim_ints,&
!$OMP                                  shm_stor_count_max_val,&
!$OMP                                  cell,&
!$OMP                                  screen_coeffs_set,&
!$OMP                                  screen_coeffs_kind,&
!$OMP                                  screen_coeffs_pgf,&
!$OMP                                  radii_pgf,&
!$OMP                                  nkind,&
!$OMP                                  ispin,&
!$OMP                                  is_anti_symmetric,&
!$OMP                                  shm_atomic_block_offset,&
!$OMP                                  shm_set_offset,&
!$OMP                                  shm_block_offset,&
!$OMP                                  shm_task_counter,&
!$OMP                                  shm_task_list,&
!$OMP                                  shm_total_bins,&
!$OMP                                  shm_master_x_data,&
!$OMP                                  shm_pmax_atom,&
!$OMP                                  shm_pmax_block,&
!$OMP                                  shm_atomic_pair_list,&
!$OMP                                  shm_mem_compression_counter,&
!$OMP                                  shared_dev, &
!$OMP                                  do_print_load_balance_info,use_libgint,use_libint, &
!$OMP                                  cp2k_was_compiled_with_cuda_offload, &
!$OMP                                  cp2k_was_compiled_with_libint, &
!$OMP                                  cp2k_was_compiled_with_libGint, &
!$OMP                                  my_nspins) &
!$OMP PRIVATE(ln_10,i_thread,actual_x_data,do_periodic,screening_parameter,potential_parameter,&
!$OMP         general_parameter,load_balance_parameter,memory_parameter,cache_size,bits_max_val,&
!$OMP         basis_parameter,basis_info,treat_lsd_in_core,ncpu,n_processes,neris_total,neris_incore,&
!$OMP         neris_disk,neris_onthefly,mem_eris,mem_eris_disk,mem_max_val,compression_factor,&
!$OMP         compression_factor_disk,nprim_ints,neris_tmp,max_val_memory,max_am,do_p_screening,&
!$OMP         max_set,particle_set,atomic_kind_set,natom,kind_of,ncos_max,nsgf_max,ikind,&
!$OMP         nseta,npgfa,la_max,nsgfa,primitive_integrals,pbd_buf,pbc_buf,pad_buf,pac_buf,kbd_buf,kbc_buf,&
!$OMP         kad_buf,kac_buf,ee_work2,ee_buffer1,ee_buffer2,ee_primitives_tmp,max_contraction,&
!$OMP         max_pgf,jkind,lb_max,nsetb,npgfb,first_sgfb,sphi_b,nsgfb,ncob,sgfb,nneighbors,pgf_list_ij,pgf_list_kl,&
!$OMP         nimages,ks_fully_occ,subtr_size_mb,use_disk_storage,counter,do_disk_storage,&
!$OMP         maxval_container_disk,maxval_cache_disk,integral_containers_disk,integral_caches_disk,eps_schwarz,&
!$OMP         log10_eps_schwarz,eps_storage,hf_fraction,buffer_overflow,logger,last_sgf_global,handle_getp,&
!$OMP         fac,handle_load,do_dynamic_load_balancing,my_bin_size,maxval_container,integral_containers,maxval_cache,&
!$OMP         integral_caches,tmp_task_list,tmp_task_list_cost,tmp_index,handle_main,coeffs_kind_max0,set_list_ij,&
!$OMP         set_list_kl,iatom_start,iatom_end,jatom_start,jatom_end,nblocks,bins_left,do_it,distribution_energy,&
!$OMP         my_thread_id,my_bin_id,handle_bin,bintime_start,my_istart,my_current_counter,latom_block,tmp_block,&
!$OMP         katom_block,katom_start,katom_end,latom_start,latom_end,pmax_blocks,list_ij,list_kl,i_set_list_ij_start,&
!$OMP         i_set_list_ij_stop,ra,rb,rab2,la_min,zeta,sphi_a_ext,nsgfl_a,sphi_a_u1,sphi_a_u2,sphi_a_u3,&
!$OMP         lb_min,zetb,sphi_b_ext,nsgfl_b,sphi_b_u1,sphi_b_u2,sphi_b_u3,katom,latom,i_set_list_kl_start,i_set_list_kl_stop,&
!$OMP         kkind,lkind,rc,rd,rcd2,pmax_atom,screen_kind_ij,screen_kind_kl,symm_fac,lc_max,lc_min,npgfc,zetc,nsgfc,sphi_c_ext,&
!$OMP         nsgfl_c,sphi_c_u1,sphi_c_u2,sphi_c_u3,ld_max,ld_min,npgfd,zetd,nsgfd,sphi_d_ext,nsgfl_d,sphi_d_u1,sphi_d_u2,&
!$OMP         sphi_d_u3,atomic_offset_bd,atomic_offset_bc,atomic_offset_ad,atomic_offset_ac,offset_bd_set,offset_bc_set,&
!$OMP         offset_ad_set,offset_ac_set,swap_id,kind_kind_idx,ptr_p_1,ptr_p_2,ptr_p_3,ptr_p_4,mem_compression_counter,&
!$OMP         mem_compression_counter_disk,max_val1,sphi_a_ext_set,sphi_b_ext_set,kset,lset,max_val2_set,max_val2,&
!$OMP         sphi_c_ext_set,sphi_d_ext_set,pmax_entry,log10_pmax,current_counter,nints,estimate_to_store_int,&
!$OMP         spherical_estimate,nbits,buffer_left,buffer_start,buffer_size,max_contraction_val,tmp_r_1,tmp_r_2,&
!$OMP         tmp_screen_pgf1,tmp_screen_pgf2,cartesian_estimate,bintime_stop,iw,memsize_after,storage_counter_integrals,&
!$OMP         stor_count_int_disk,stor_count_max_val,ene_x_aa,ene_x_bb,mb_size_p,mb_size_f,mb_size_buffers,afac,ene_x_aa_diag,&
!$OMP         ene_x_bb_diag,act_atomic_block_offset,act_set_offset,j,handle_dist_ks,tmp_i8,tmp_i4,dft_control,&
!$OMP         etmp,nkimages,img,bin,eps_scaling_str,eps_schwarz_min_str, &
!$OMP         i,inla,nla,gcc,first_set_of_atom,max_abs_delta_KS, screened, &
!$OMP         iatom_set,jatom_set,katom_set,latom_set,use_only_alpha_spin)

      ln_10 = LOG(10.0_dp)
      i_thread = 0
!$    i_thread = omp_get_thread_num()

      actual_x_data => x_data(irep, i_thread + 1)
!$OMP MASTER
      shm_master_x_data => x_data(irep, 1)
!$OMP END MASTER
!$OMP BARRIER

      do_periodic = actual_x_data%periodic_parameter%do_periodic

      IF (do_periodic) THEN
         ! ** Rebuild neighbor lists in case the cell has changed (i.e. NPT MD)
         actual_x_data%periodic_parameter%number_of_shells = actual_x_data%periodic_parameter%mode
         CALL hfx_create_neighbor_cells(actual_x_data, actual_x_data%periodic_parameter%number_of_shells_from_input, &
                                        cell, i_thread)
      END IF

      screening_parameter = actual_x_data%screening_parameter
      potential_parameter = actual_x_data%potential_parameter

      general_parameter = actual_x_data%general_parameter
      load_balance_parameter => actual_x_data%load_balance_parameter
      memory_parameter => actual_x_data%memory_parameter

      cache_size = memory_parameter%cache_size
      bits_max_val = memory_parameter%bits_max_val

      basis_parameter => actual_x_data%basis_parameter
      basis_info => actual_x_data%basis_info

      treat_lsd_in_core = general_parameter%treat_lsd_in_core

      ncpu = para_env%num_pe
      n_processes = ncpu*n_threads

      !! initialize some counters
      neris_total = 0_int_8
      neris_incore = 0_int_8
      neris_disk = 0_int_8
      neris_onthefly = 0_int_8
      mem_eris = 0_int_8
      mem_eris_disk = 0_int_8
      mem_max_val = 0_int_8
      compression_factor = 0.0_dp
      compression_factor_disk = 0.0_dp
      nprim_ints = 0_int_8
      neris_tmp = 0_int_8
      max_val_memory = 1_int_8

      ! DELETE-BEFORE-PULL-REQUEST (basis-verify): tripwire for undispatched call sites. This is the
      ! libint/libGint reference routine, so reaching it with libheric selected means the caller has no
      ! hfx_libheric_integrate_four_center dispatch. The flags set below cover only libint, libGint and
      ! both, so without this abort the engine is never chosen and exchange comes out silently as zero.
      IF (general_parameter%hfx_library == hfx_library_is_libheric) THEN
         CPABORT("libheric reached the libint/libGint reference - no dispatch at this call site")
      END IF

      ! Set the integral engine
      IF (general_parameter%hfx_library == hfx_library_is_libint) THEN
         use_libint = .true.
         use_libGint = .false.
      END IF
      IF (general_parameter%hfx_library == hfx_library_is_libGint) THEN
         use_libint = .false.
         use_libGint = .true.
      END IF
      IF (general_parameter%hfx_library == hfx_library_is_both) THEN
         use_libint = .true.
         use_libGint = .true.
      END IF

      max_am = basis_info%max_am

      CALL get_qs_env(qs_env=qs_env, &
                      atomic_kind_set=atomic_kind_set, &
                      particle_set=particle_set, &
                      dft_control=dft_control)
      IF (dft_control%do_admm) CALL get_admm_env(qs_env%admm_env, matrix_ks_aux_fit_hfx=matrix_ks_aux_fit_hfx)

      do_p_screening = screening_parameter%do_initial_p_screening
      ! Special treatment for MP2 with initial density screening
      IF (do_p_screening) THEN
         IF (ASSOCIATED(qs_env%mp2_env)) THEN
            IF ((qs_env%mp2_env%ri_grad%free_hfx_buffer)) THEN
               do_p_screening = ((qs_env%mp2_env%p_screen) .AND. (qs_env%mp2_env%not_last_hfx))
            ELSE
               do_p_screening = .FALSE.
            END IF
         END IF
      END IF
      max_set = basis_info%max_set
      natom = SIZE(particle_set, 1)

      ! Number of image matrices in k-point calculations (nkimages==1 -> no kpoints)
      nkimages = dft_control%nimages
      CPASSERT(nkimages == 1)

      CALL get_atomic_kind_set(atomic_kind_set=atomic_kind_set, kind_of=kind_of)

      !! precompute maximum nco and allocate scratch
      ncos_max = 0
      nsgf_max = 0
      DO iatom = 1, natom
         ikind = kind_of(iatom)
         nseta = basis_parameter(ikind)%nset
         npgfa => basis_parameter(ikind)%npgf
         la_max => basis_parameter(ikind)%lmax
         nsgfa => basis_parameter(ikind)%nsgf
         DO iset = 1, nseta
            ncos_max = MAX(ncos_max, ncoset(la_max(iset)))
            nsgf_max = MAX(nsgf_max, nsgfa(iset))
         END DO
      END DO
      !! Allocate the arrays for the integrals.
      ALLOCATE (primitive_integrals(nsgf_max**4))
      primitive_integrals = 0.0_dp

      ALLOCATE (pbd_buf(nsgf_max**2))
      ALLOCATE (pbc_buf(nsgf_max**2))
      ALLOCATE (pad_buf(nsgf_max**2))
      ALLOCATE (pac_buf(nsgf_max**2))
      ALLOCATE (kbd_buf(nsgf_max**2))
      ALLOCATE (kbc_buf(nsgf_max**2))
      ALLOCATE (kad_buf(nsgf_max**2))
      ALLOCATE (kac_buf(nsgf_max**2))
      ALLOCATE (ee_work2(ncos_max**4))
      ALLOCATE (ee_buffer1(ncos_max**4))
      ALLOCATE (ee_buffer2(ncos_max**4))
      ALLOCATE (ee_primitives_tmp(nsgf_max**4))

      IF (my_nspins == 0) my_nspins = dft_control%nspins

      ALLOCATE (max_contraction(max_set, natom))

      max_contraction = 0.0_dp
      max_pgf = 0
      DO jatom = 1, natom
         jkind = kind_of(jatom)
         lb_max => basis_parameter(jkind)%lmax
         nsetb = basis_parameter(jkind)%nset
         npgfb => basis_parameter(jkind)%npgf
         first_sgfb => basis_parameter(jkind)%first_sgf
         sphi_b => basis_parameter(jkind)%sphi
         nsgfb => basis_parameter(jkind)%nsgf
         DO jset = 1, nsetb
            ! takes the primitive to contracted transformation into account
            ncob = npgfb(jset)*ncoset(lb_max(jset))
            sgfb = first_sgfb(1, jset)
            ! if the primitives are assumed to be all of max_val2, max_val2*p2s_b becomes
            ! the maximum value after multiplication with sphi_b
            max_contraction(jset, jatom) = MAXVAL([(SUM(ABS(sphi_b(1:ncob, i))), i=sgfb, sgfb + nsgfb(jset) - 1)])
            max_pgf = MAX(max_pgf, npgfb(jset))
         END DO
      END DO

      ! ** Allocate buffers for pgf_lists
      nneighbors = SIZE(actual_x_data%neighbor_cells)
      ALLOCATE (pgf_list_ij(max_pgf**2))
      ALLOCATE (pgf_list_kl(max_pgf**2))
      ALLOCATE (nimages(max_pgf**2))

      DO i = 1, max_pgf**2
         ALLOCATE (pgf_list_ij(i)%image_list(nneighbors))
         ALLOCATE (pgf_list_kl(i)%image_list(nneighbors))
      END DO
!$OMP BARRIER
!$OMP MASTER
      !! Calculate helper array that stores if a certain atomic pair is associated in the KS matrix
      IF (my_geo_change) THEN
         CALL get_atomic_block_maps(ks_matrix(1, 1)%matrix, basis_parameter, kind_of, &
                                    shm_master_x_data%is_assoc_atomic_block, &
                                    shm_master_x_data%number_of_p_entries, &
                                    para_env, &
                                    shm_master_x_data%atomic_block_offset, &
                                    shm_master_x_data%set_offset, &
                                    shm_master_x_data%block_offset, &
                                    shm_master_x_data%map_atoms_to_cpus, &
                                    nkind)

         shm_is_assoc_atomic_block => shm_master_x_data%is_assoc_atomic_block

         !! Get occupation of KS-matrix
         ks_fully_occ = .TRUE.
         outer: DO iatom = 1, natom
            DO jatom = iatom, natom
               IF (shm_is_assoc_atomic_block(jatom, iatom) == 0) THEN
                  ks_fully_occ = .FALSE.
                  EXIT outer
               END IF
            END DO
         END DO outer

         IF (.NOT. ks_fully_occ) THEN
            CALL cp_warn(__LOCATION__, &
                         "The Kohn Sham matrix is not 100% occupied. This "// &
                         "may result in incorrect Hartree-Fock results. Setting "// &
                         "MIN_PAIR_LIST_RADIUS to -1 in the QS section ensures a "// &
                         "fully occupied KS matrix. For more information "// &
                         "see FAQ: https://www.cp2k.org/faq:hfx_eps_warning")
         END IF
      END IF

      ! ** Set pointers
      shm_number_of_p_entries = shm_master_x_data%number_of_p_entries
      shm_is_assoc_atomic_block => shm_master_x_data%is_assoc_atomic_block
      shm_atomic_block_offset => shm_master_x_data%atomic_block_offset
      shm_set_offset => shm_master_x_data%set_offset
      shm_block_offset => shm_master_x_data%block_offset
!$OMP END MASTER
!$OMP BARRIER

      ! ** Reset storage counter given by MAX_MEMORY by subtracting all buffers
      ! ** Fock and density Matrices (shared)
      subtr_size_mb = 2_int_8*shm_block_offset(ncpu + 1)
      ! ** if non restricted ==> alpha/beta spin
      IF (.NOT. treat_lsd_in_core) THEN
         IF (my_nspins == 2) subtr_size_mb = subtr_size_mb*2_int_8
      END IF
      ! ** Initial P only MAX(alpha,beta) (shared)
      IF (do_p_screening .OR. screening_parameter%do_p_screening_forces) THEN
         subtr_size_mb = subtr_size_mb + memory_parameter%size_p_screen
      END IF
      ! ** In core forces require their own initial P
      IF (screening_parameter%do_p_screening_forces) THEN
         IF (memory_parameter%treat_forces_in_core) THEN
            subtr_size_mb = subtr_size_mb + memory_parameter%size_p_screen
         END IF
      END IF
      ! ** primitive buffer (not shared by the threads)
      subtr_size_mb = subtr_size_mb + nsgf_max**4*n_threads
      ! ** density + fock buffers
      subtr_size_mb = subtr_size_mb + 8_int_8*nsgf_max**2*n_threads
      ! ** screening functions (shared)
      ! ** coeffs_pgf
      subtr_size_mb = subtr_size_mb + max_pgf**2*max_set**2*nkind**2
      ! ** coeffs_set
      subtr_size_mb = subtr_size_mb + max_set**2*nkind**2
      ! ** coeffs_kind
      subtr_size_mb = subtr_size_mb + nkind**2
      ! ** radii_pgf
      subtr_size_mb = subtr_size_mb + max_pgf**2*max_set**2*nkind**2

      ! ** is_assoc (shared)
      subtr_size_mb = subtr_size_mb + natom**2

      ! ** pmax_atom (shared)
      IF (do_p_screening) THEN
         subtr_size_mb = subtr_size_mb + natom**2
      END IF
      IF (screening_parameter%do_p_screening_forces) THEN
         IF (memory_parameter%treat_forces_in_core) THEN
            subtr_size_mb = subtr_size_mb + natom**2
         END IF
      END IF

      ! ** Convert into MiB's
      subtr_size_mb = subtr_size_mb*8_int_8/1024_int_8/1024_int_8

      ! ** Subtracting all these buffers from MAX_MEMORY yields the amount
      ! ** of RAM that is left for the compressed integrals. When using threads
      ! ** all the available memory is shared among all n_threads. i.e. the faster
      ! ** ones can steal from the slower ones

      CALL hfx_reset_memory_usage_counter(memory_parameter, subtr_size_mb)

      use_disk_storage = .FALSE.
      counter = 0_int_8
      do_disk_storage = memory_parameter%do_disk_storage
      IF (do_disk_storage) THEN
         maxval_container_disk => actual_x_data%store_ints%maxval_container_disk
         maxval_cache_disk => actual_x_data%store_ints%maxval_cache_disk

         integral_containers_disk => actual_x_data%store_ints%integral_containers_disk
         integral_caches_disk => actual_x_data%store_ints%integral_caches_disk
      END IF

      IF (my_geo_change) THEN
         memory_parameter%ram_counter = HUGE(memory_parameter%ram_counter)
      END IF

      IF (my_geo_change) THEN
         memory_parameter%recalc_forces = .TRUE.
      ELSE
         IF (.NOT. memory_parameter%treat_forces_in_core) memory_parameter%recalc_forces = .TRUE.
      END IF

      !! Get screening parameter
      eps_schwarz = screening_parameter%eps_schwarz
      IF (eps_schwarz <= 0.0_dp) THEN
         log10_eps_schwarz = log_zero
      ELSE
         log10_eps_schwarz = LOG10(eps_schwarz)
      END IF
      !! get storage epsilon
      eps_storage = eps_schwarz*memory_parameter%eps_storage_scaling

      !! If we have a hybrid functional, we may need only a fraction of exact exchange
      hf_fraction = general_parameter%fraction

      !! The number of integrals that fit into the given MAX_MEMORY

      !! Parameters related to the potential 1/r, erf(wr)/r, erfc(wr/r)
      potential_parameter = actual_x_data%potential_parameter

      !! Variable to check if we calculate the integrals in-core or on the fly
      !! If TRUE -> on the fly
      IF (.NOT. memory_parameter%do_all_on_the_fly) THEN
         buffer_overflow = .FALSE.
      ELSE
         buffer_overflow = .TRUE.
      END IF
      logger => cp_get_default_logger()

      !! Helper array to map local basis function indices to global ones
      ALLOCATE (last_sgf_global(0:natom))
      last_sgf_global(0) = 0
      DO iatom = 1, natom
         ikind = kind_of(iatom)
         last_sgf_global(iatom) = last_sgf_global(iatom - 1) + basis_parameter(ikind)%nsgf_total
      END DO
!$OMP BARRIER
!$OMP MASTER
      !! Let master thread get the density (avoid problems with MPI)
      !! Get the full density from all the processors
      NULLIFY (full_density_alpha, full_density_beta)
      ALLOCATE (full_density_alpha(shm_block_offset(ncpu + 1), nkimages))
      IF (.NOT. treat_lsd_in_core .OR. my_nspins == 1) THEN
         CALL timeset(routineN//"_getP", handle_getP)
         DO img = 1, nkimages
            CALL get_full_density(para_env, full_density_alpha(:, img), rho_ao(ispin, img)%matrix, shm_number_of_p_entries, &
                                  shm_master_x_data%block_offset, &
                                  kind_of, basis_parameter, get_max_vals_spin=.FALSE., antisymmetric=is_anti_symmetric)
         END DO

         IF (my_nspins == 2) THEN
            ALLOCATE (full_density_beta(shm_block_offset(ncpu + 1), nkimages))
            DO img = 1, nkimages
               CALL get_full_density(para_env, full_density_beta(:, img), rho_ao(2, img)%matrix, shm_number_of_p_entries, &
                                     shm_master_x_data%block_offset, &
                                     kind_of, basis_parameter, get_max_vals_spin=.FALSE., antisymmetric=is_anti_symmetric)
            END DO
         END IF
         CALL timestop(handle_getP)

         !! Calculate the max values of the density matrix actual_pmax stores the data from the actual density matrix
         !! and x_data%initial_p stores the same for the initial guess. The initial guess is updated only in the case of
         !! a changed geometry
         NULLIFY (shm_initial_p)
         IF (do_p_screening) THEN
            shm_initial_p => shm_master_x_data%initial_p
            shm_pmax_atom => shm_master_x_data%pmax_atom
            IF (my_geo_change) THEN
               CALL update_pmax_mat(shm_master_x_data%initial_p, &
                                    shm_master_x_data%map_atom_to_kind_atom, &
                                    shm_master_x_data%set_offset, &
                                    shm_master_x_data%atomic_block_offset, &
                                    shm_pmax_atom, &
                                    full_density_alpha, full_density_beta, &
                                    natom, kind_of, basis_parameter, &
                                    nkind, shm_master_x_data%is_assoc_atomic_block, my_nspins)
            END IF
         END IF
      ELSE
         IF (do_p_screening) THEN
            CALL timeset(routineN//"_getP", handle_getP)
            DO img = 1, nkimages
               CALL get_full_density(para_env, full_density_alpha(:, img), rho_ao(1, img)%matrix, shm_number_of_p_entries, &
                                     shm_master_x_data%block_offset, &
                                     kind_of, basis_parameter, get_max_vals_spin=.TRUE., &
                                     rho_beta=rho_ao(2, img)%matrix, antisymmetric=is_anti_symmetric)
            END DO
            CALL timestop(handle_getP)

            !! Calculate the max values of the density matrix actual_pmax stores the data from the actual density matrix
            !! and x_data%initial_p stores the same for the initial guess. The initial guess is updated only in the case of
            !! a changed geometry
            NULLIFY (shm_initial_p)
            shm_initial_p => actual_x_data%initial_p
            shm_pmax_atom => shm_master_x_data%pmax_atom
            IF (my_geo_change) THEN
               CALL update_pmax_mat(shm_master_x_data%initial_p, &
                                    shm_master_x_data%map_atom_to_kind_atom, &
                                    shm_master_x_data%set_offset, &
                                    shm_master_x_data%atomic_block_offset, &
                                    shm_pmax_atom, &
                                    full_density_alpha, full_density_beta, &
                                    natom, kind_of, basis_parameter, &
                                    nkind, shm_master_x_data%is_assoc_atomic_block, my_nspins)
            END IF
         END IF
         ! ** Now get the density(ispin)
         DO img = 1, nkimages
            CALL get_full_density(para_env, full_density_alpha(:, img), rho_ao(ispin, img)%matrix, shm_number_of_p_entries, &
                                  shm_master_x_data%block_offset, &
                                  kind_of, basis_parameter, get_max_vals_spin=.FALSE., &
                                  antisymmetric=is_anti_symmetric)
         END DO
      END IF

      NULLIFY (full_ks_alpha, full_ks_beta)
      ALLOCATE (shm_master_x_data%full_ks_alpha(shm_block_offset(ncpu + 1), nkimages))
      full_ks_alpha => shm_master_x_data%full_ks_alpha
      full_ks_alpha = 0.0_dp

      IF (.NOT. treat_lsd_in_core) THEN
         IF (my_nspins == 2) THEN
            ALLOCATE (shm_master_x_data%full_ks_beta(shm_block_offset(ncpu + 1), nkimages))
            full_ks_beta => shm_master_x_data%full_ks_beta
            full_ks_beta = 0.0_dp
         END IF
      END IF

!$OMP END MASTER
!$OMP BARRIER

      !! Initialize schwarz screening matrices for near field estimates and boxing screening matrices
      !! for far field estimates. The update is only performed if the geomtry of the system changed.
      !! If the system is periodic, then the corresponding routines are called and some variables
      !! are initialized

      IF (.NOT. shm_master_x_data%screen_funct_is_initialized) THEN
         CALL calc_pair_dist_radii(qs_env, basis_parameter, &
                                   shm_master_x_data%pair_dist_radii_pgf, max_set, max_pgf, eps_schwarz, &
                                   n_threads, i_thread)
!$OMP BARRIER
         CALL calc_screening_functions(qs_env, basis_parameter, actual_x_data%eri4_context, shm_master_x_data%potential_parameter, &
                                       shm_master_x_data%screen_funct_coeffs_set, &
                                       shm_master_x_data%screen_funct_coeffs_kind, &
                                       shm_master_x_data%screen_funct_coeffs_pgf, &
                                       shm_master_x_data%pair_dist_radii_pgf, &
                                       max_set, max_pgf, n_threads, i_thread)

!$OMP MASTER
         shm_master_x_data%screen_funct_is_initialized = .TRUE.
!$OMP END MASTER
      END IF
!$OMP BARRIER

!$OMP MASTER
      screen_coeffs_set => shm_master_x_data%screen_funct_coeffs_set
      screen_coeffs_kind => shm_master_x_data%screen_funct_coeffs_kind
      screen_coeffs_pgf => shm_master_x_data%screen_funct_coeffs_pgf
      radii_pgf => shm_master_x_data%pair_dist_radii_pgf
!$OMP END MASTER
!$OMP BARRIER

      !! Initialize a prefactor depending on the fraction and the number of spins
      IF (my_nspins == 1) THEN
         fac = 0.5_dp*hf_fraction
      ELSE
         fac = 1.0_dp*hf_fraction
      END IF

      !! Call routines that distribute the load on all processes. If we want to screen on a initial density matrix, there is
      !! an optional parameter. Of course, this is only done if the geometry did change
!$OMP BARRIER
!$OMP MASTER
      CALL timeset(routineN//"_load", handle_load)
!$OMP END MASTER
!$OMP BARRIER
      IF (my_geo_change) THEN
         IF (actual_x_data%b_first_load_balance_energy) THEN
            CALL hfx_load_balance(actual_x_data, eps_schwarz, particle_set, max_set, para_env, &
                                  screen_coeffs_set, screen_coeffs_kind, &
                                  shm_is_assoc_atomic_block, do_periodic, load_balance_parameter, &
                                  kind_of, basis_parameter, shm_initial_p, shm_pmax_atom, i_thread, n_threads, &
                                  cell, do_p_screening, actual_x_data%map_atom_to_kind_atom, &
                                  nkind, hfx_do_eval_energy, shm_pmax_block, use_virial=.FALSE.)
            actual_x_data%b_first_load_balance_energy = .FALSE.
         ELSE
            CALL hfx_update_load_balance(actual_x_data, para_env, &
                                         load_balance_parameter, &
                                         i_thread, n_threads, hfx_do_eval_energy)
         END IF
      END IF
!$OMP BARRIER
!$OMP MASTER
      CALL timestop(handle_load)
!$OMP END MASTER
!$OMP BARRIER

      use_only_alpha_spin = treat_lsd_in_core .or. .not. my_nspins == 2

      ! Set up the gpu enviroment for libGint
      if (use_libGint) then

         call offload_activate_chosen_device()

         ! At least once, and before any other call from all OMP threads
         call cp_libGint_init(actual_x_data)

         ! At least at geo change
         call libGint_update_env(fac, memory_parameter, do_periodic, cell, actual_x_data, &
                                 nneighbors, max_pgf, natom, kind_of, particle_set, basis_parameter)

         ! Every cycle, comunicate the updated density to libGint
         if (use_only_alpha_spin) then
            call libGint_set_density(full_density_alpha)
         else
            call libGint_set_density(full_density_alpha, full_density_beta)
         end if
      end if
      !!!

      !! Start calculating integrals of the form (ab|cd) or (ij|kl)
      !! In order to do so, there is a main four-loop structure that takes into account the two symmetries
      !!
      !!   (ab|cd) = (ba|cd) = (ab|dc) = (ba|dc)
      !!
      !! by iterating in the following way
      !!
      !! DO iatom=1,natom               and       DO katom=1,natom
      !!   DO jatom=iatom,natom                     DO latom=katom,natom
      !!
      !! The third symmetry
      !!
      !!  (ab|cd) = (cd|ab)
      !!
      !! is taken into account by the following criterion:
      !!
      !! IF(katom+latom<=iatom+jatom)  THEN
      !!   IF( ((iatom+jatom)==(katom+latom) ) .AND.(katom<iatom)) CYCLE
      !!
      !! Depending on the degeneracy of an integral the exchange contribution is multiplied by a corresponding
      !! factor ( symm_fac ).
      !!
      !! If one quartet does not pass the screening we CYCLE on the outer most possible loop. Thats why we use
      !! different hierarchies of short range screening matrices.
      !!
      !! If we do a parallel run, each process owns a unique array of workloads. Here, a workload is
      !! defined as :
      !!
      !! istart, jstart, kstart, lstart, number_of_atom_quartets, initial_cpu_id
      !!
      !! This tells the process where to start the main loops and how many bunches of integrals it has to
      !! calculate. The original parallelization is a simple modulo distribution that is binned and
      !! optimized in the load_balance routines. Since the Monte Carlo routines can swap processors,
      !! we need to know which was the initial cpu_id.
      !! Furthermore, the indices iatom, jatom, katom, latom have to be set to istart, jstart, kstart and
      !! lstart only the first time the loop is executed. All subsequent loops have to start with one or
      !! iatom and katom respectively. Therefore, we use flags like first_j_loop etc.

      !! LibGint follows the same patter, distributing integrals over mpi and openmp with a shared-over-mpi
      !! density and fock matrix. The main differences are that the fock matrix is not in a valid state
      !! until after the libGint_get_fock_matrix has returned -in approximately a thousand lines-,
      !! and the integrals are not saved in memory, but recomputed each cycle

      do_dynamic_load_balancing = .TRUE.

      IF (n_threads == 1 .OR. do_disk_storage) do_dynamic_load_balancing = .FALSE.

      IF (do_dynamic_load_balancing) THEN
         my_bin_size = SIZE(actual_x_data%distribution_energy)
      ELSE
         my_bin_size = 1
      END IF
      !! We do not need the containers if MAX_MEM = 0
      IF (.NOT. memory_parameter%do_all_on_the_fly) THEN
         !! IF new md step -> reinitialize containers
         IF (my_geo_change) THEN
            CALL dealloc_containers(actual_x_data%store_ints, memory_parameter%actual_memory_usage)
            CALL alloc_containers(actual_x_data%store_ints, my_bin_size)

            DO bin = 1, my_bin_size
               maxval_container => actual_x_data%store_ints%maxval_container(bin)
               integral_containers => actual_x_data%store_ints%integral_containers(:, bin)
               CALL hfx_init_container(maxval_container, memory_parameter%actual_memory_usage, .FALSE.)
               DO i = 1, 64
                  CALL hfx_init_container(integral_containers(i), memory_parameter%actual_memory_usage, .FALSE.)
               END DO
            END DO
         END IF

         !! Decompress the first cache for maxvals and integrals
         IF (.NOT. my_geo_change) THEN
            DO bin = 1, my_bin_size
               maxval_cache => actual_x_data%store_ints%maxval_cache(bin)
               maxval_container => actual_x_data%store_ints%maxval_container(bin)
               integral_caches => actual_x_data%store_ints%integral_caches(:, bin)
               integral_containers => actual_x_data%store_ints%integral_containers(:, bin)
               CALL hfx_decompress_first_cache(bits_max_val, maxval_cache, maxval_container, &
                                               memory_parameter%actual_memory_usage, .FALSE.)
               DO i = 1, 64
                  CALL hfx_decompress_first_cache(i, integral_caches(i), integral_containers(i), &
                                                  memory_parameter%actual_memory_usage, .FALSE.)
               END DO
            END DO
         END IF
      END IF

      !! Since the I/O routines are no thread-safe, i.e. the procedure to get the unit number, put a lock here
!$OMP CRITICAL(hfxenergy_io_critical)
      !! If we do disk storage, we have to initialize the containers/caches
      IF (do_disk_storage) THEN
         !! IF new md step -> reinitialize containers
         IF (my_geo_change) THEN
            CALL hfx_init_container(maxval_container_disk, memory_parameter%actual_memory_usage_disk, do_disk_storage)
            DO i = 1, 64
               CALL hfx_init_container(integral_containers_disk(i), memory_parameter%actual_memory_usage_disk, do_disk_storage)
            END DO
         END IF
         !! Decompress the first cache for maxvals and integrals
         IF (.NOT. my_geo_change) THEN
            CALL hfx_decompress_first_cache(bits_max_val, maxval_cache_disk, maxval_container_disk, &
                                            memory_parameter%actual_memory_usage_disk, .TRUE.)
            DO i = 1, 64
               CALL hfx_decompress_first_cache(i, integral_caches_disk(i), integral_containers_disk(i), &
                                               memory_parameter%actual_memory_usage_disk, .TRUE.)
            END DO
         END IF
      END IF
!$OMP END CRITICAL(hfxenergy_io_critical)

!$OMP BARRIER
!$OMP MASTER

      IF (do_dynamic_load_balancing) THEN
         ! ** Lets construct the task list
         shm_total_bins = 0
         DO i = 1, n_threads
            shm_total_bins = shm_total_bins + SIZE(x_data(irep, i)%distribution_energy)
         END DO
         ALLOCATE (tmp_task_list(shm_total_bins))
         shm_task_counter = 0
         DO i = 1, n_threads
            DO bin = 1, SIZE(x_data(irep, i)%distribution_energy)
               shm_task_counter = shm_task_counter + 1
               tmp_task_list(shm_task_counter)%thread_id = i
               tmp_task_list(shm_task_counter)%bin_id = bin
               tmp_task_list(shm_task_counter)%cost = x_data(irep, i)%distribution_energy(bin)%cost
            END DO
         END DO

         ! ** Now sort the task list
         ALLOCATE (tmp_task_list_cost(shm_total_bins))
         ALLOCATE (tmp_index(shm_total_bins))

         DO i = 1, shm_total_bins
            tmp_task_list_cost(i) = tmp_task_list(i)%cost
         END DO

         CALL sort(tmp_task_list_cost, shm_total_bins, tmp_index)

         ALLOCATE (shm_master_x_data%task_list(shm_total_bins))

         DO i = 1, shm_total_bins
            shm_master_x_data%task_list(i) = tmp_task_list(tmp_index(shm_total_bins - i + 1))
         END DO

         shm_task_list => shm_master_x_data%task_list
         shm_task_counter = 0

         DEALLOCATE (tmp_task_list_cost, tmp_index, tmp_task_list)
      END IF
!$OMP END MASTER
!$OMP BARRIER

      IF (my_bin_size > 0) THEN
         maxval_container => actual_x_data%store_ints%maxval_container(1)
         maxval_cache => actual_x_data%store_ints%maxval_cache(1)

         integral_containers => actual_x_data%store_ints%integral_containers(:, 1)
         integral_caches => actual_x_data%store_ints%integral_caches(:, 1)
      END IF

!$OMP BARRIER
!$OMP MASTER
      CALL timeset(routineN//"_main", handle_main)
!$OMP END MASTER
!$OMP BARRIER

      coeffs_kind_max0 = MAXVAL(screen_coeffs_kind(:, :)%x(2))
      ALLOCATE (set_list_ij((max_set*load_balance_parameter%block_size)**2))
      ALLOCATE (set_list_kl((max_set*load_balance_parameter%block_size)**2))

!$OMP BARRIER
!$OMP MASTER

      !! precalculate maximum density matrix elements in blocks
      actual_x_data%pmax_block = 0.0_dp
      shm_pmax_block => actual_x_data%pmax_block
      IF (do_p_screening) THEN
         DO iatom_block = 1, SIZE(actual_x_data%blocks)
            iatom_start = actual_x_data%blocks(iatom_block)%istart
            iatom_end = actual_x_data%blocks(iatom_block)%iend
            DO jatom_block = 1, SIZE(actual_x_data%blocks)
               jatom_start = actual_x_data%blocks(jatom_block)%istart
               jatom_end = actual_x_data%blocks(jatom_block)%iend
               shm_pmax_block(iatom_block, jatom_block) = MAXVAL(shm_pmax_atom(iatom_start:iatom_end, jatom_start:jatom_end))
            END DO
         END DO
      END IF
      shm_atomic_pair_list => actual_x_data%atomic_pair_list
      IF (my_geo_change) THEN
         CALL build_atomic_pair_list(natom, shm_atomic_pair_list, kind_of, basis_parameter, particle_set, &
                                     do_periodic, screen_coeffs_kind, coeffs_kind_max0, log10_eps_schwarz, cell, &
                                     actual_x_data%blocks)
      END IF

      my_bin_size = SIZE(actual_x_data%distribution_energy)
      ! reset timings for the new SCF round
      IF (my_geo_change) THEN
         DO bin = 1, my_bin_size
            actual_x_data%distribution_energy(bin)%time_first_scf = 0.0_dp
            actual_x_data%distribution_energy(bin)%time_other_scf = 0.0_dp
            actual_x_data%distribution_energy(bin)%time_forces = 0.0_dp
         END DO
      END IF
!$OMP END MASTER
!$OMP BARRIER

      my_bin_size = SIZE(actual_x_data%distribution_energy)
      nblocks = load_balance_parameter%nblocks

      bins_left = .TRUE.
      do_it = .TRUE.
      bin = 0
      ! Main cycle starts here
      DO WHILE (bins_left)
         ! Check if this thread can run this bin
         IF (.NOT. do_dynamic_load_balancing) THEN
            bin = bin + 1
            IF (bin > my_bin_size) THEN
               do_it = .FALSE.
               bins_left = .FALSE.
            ELSE
               do_it = .TRUE.
               bins_left = .TRUE.
               distribution_energy => actual_x_data%distribution_energy(bin)
            END IF
         ELSE
!$OMP CRITICAL(hfxenergy_critical)
            shm_task_counter = shm_task_counter + 1
            IF (shm_task_counter <= shm_total_bins) THEN
               my_thread_id = shm_task_list(shm_task_counter)%thread_id
               my_bin_id = shm_task_list(shm_task_counter)%bin_id
               IF (.NOT. memory_parameter%do_all_on_the_fly) THEN
                  maxval_cache => x_data(irep, my_thread_id)%store_ints%maxval_cache(my_bin_id)
                  maxval_container => x_data(irep, my_thread_id)%store_ints%maxval_container(my_bin_id)
                  integral_caches => x_data(irep, my_thread_id)%store_ints%integral_caches(:, my_bin_id)
                  integral_containers => x_data(irep, my_thread_id)%store_ints%integral_containers(:, my_bin_id)
               END IF
               distribution_energy => x_data(irep, my_thread_id)%distribution_energy(my_bin_id)
               do_it = .TRUE.
               bins_left = .TRUE.
               IF (my_geo_change) THEN
                  distribution_energy%ram_counter = HUGE(distribution_energy%ram_counter)
               END IF
               counter = 0_Int_8
            ELSE
               do_it = .FALSE.
               bins_left = .FALSE.
            END IF
!$OMP END CRITICAL(hfxenergy_critical)
         END IF
         IF (.NOT. do_it) CYCLE

!$OMP MASTER
         CALL timeset(routineN//"_bin", handle_bin)
!$OMP END MASTER

         bintime_start = m_walltime()
         my_istart = distribution_energy%istart
         my_current_counter = 0
         IF (distribution_energy%number_of_atom_quartets == 0 .OR. &
             my_istart == -1_int_8) my_istart = nblocks**4
         atomic_blocks: DO atom_block = my_istart, nblocks**4 - 1, n_processes
            latom_block = INT(MODULO(atom_block, nblocks)) + 1
            tmp_block = atom_block/nblocks
            katom_block = INT(MODULO(tmp_block, nblocks)) + 1
            IF (latom_block < katom_block) CYCLE atomic_blocks
            tmp_block = tmp_block/nblocks
            jatom_block = INT(MODULO(tmp_block, nblocks)) + 1
            tmp_block = tmp_block/nblocks
            iatom_block = INT(MODULO(tmp_block, nblocks)) + 1
            IF (jatom_block < iatom_block) CYCLE atomic_blocks
            my_current_counter = my_current_counter + 1
            IF (my_current_counter > distribution_energy%number_of_atom_quartets) EXIT atomic_blocks

            iatom_start = actual_x_data%blocks(iatom_block)%istart
            iatom_end = actual_x_data%blocks(iatom_block)%iend
            jatom_start = actual_x_data%blocks(jatom_block)%istart
            jatom_end = actual_x_data%blocks(jatom_block)%iend
            katom_start = actual_x_data%blocks(katom_block)%istart
            katom_end = actual_x_data%blocks(katom_block)%iend
            latom_start = actual_x_data%blocks(latom_block)%istart
            latom_end = actual_x_data%blocks(latom_block)%iend

            pmax_blocks = MAX(shm_pmax_block(katom_block, iatom_block), &
                              shm_pmax_block(latom_block, jatom_block), &
                              shm_pmax_block(latom_block, iatom_block), &
                              shm_pmax_block(katom_block, jatom_block))

            IF (2.0_dp*coeffs_kind_max0 + pmax_blocks < log10_eps_schwarz) CYCLE atomic_blocks

            CALL build_pair_list(natom, list_ij, set_list_ij, iatom_start, iatom_end, &
                                 jatom_start, jatom_end, &
                                 kind_of, basis_parameter, particle_set, &
                                 do_periodic, screen_coeffs_set, screen_coeffs_kind, &
                                 coeffs_kind_max0, log10_eps_schwarz, cell, pmax_blocks, &
                                 shm_atomic_pair_list)

            CALL build_pair_list(natom, list_kl, set_list_kl, katom_start, katom_end, &
                                 latom_start, latom_end, &
                                 kind_of, basis_parameter, particle_set, &
                                 do_periodic, screen_coeffs_set, screen_coeffs_kind, &
                                 coeffs_kind_max0, log10_eps_schwarz, cell, pmax_blocks, &
                                 shm_atomic_pair_list)

            DO i_list_ij = 1, list_ij%n_element

               iatom = list_ij%elements(i_list_ij)%pair(1)
               jatom = list_ij%elements(i_list_ij)%pair(2)
               i_set_list_ij_start = list_ij%elements(i_list_ij)%set_bounds(1)
               i_set_list_ij_stop = list_ij%elements(i_list_ij)%set_bounds(2)
               ikind = list_ij%elements(i_list_ij)%kind_pair(1)
               jkind = list_ij%elements(i_list_ij)%kind_pair(2)
               ra = list_ij%elements(i_list_ij)%r1
               rb = list_ij%elements(i_list_ij)%r2
               rab2 = list_ij%elements(i_list_ij)%dist2

               la_max => basis_parameter(ikind)%lmax
               la_min => basis_parameter(ikind)%lmin
               npgfa => basis_parameter(ikind)%npgf
               nseta = basis_parameter(ikind)%nset
               zeta => basis_parameter(ikind)%zet
               nsgfa => basis_parameter(ikind)%nsgf
               sphi_a_ext => basis_parameter(ikind)%sphi_ext(:, :, :, :)
               nsgfl_a => basis_parameter(ikind)%nsgfl
               sphi_a_u1 = UBOUND(sphi_a_ext, 1)
               sphi_a_u2 = UBOUND(sphi_a_ext, 2)
               sphi_a_u3 = UBOUND(sphi_a_ext, 3)

               lb_max => basis_parameter(jkind)%lmax
               lb_min => basis_parameter(jkind)%lmin
               npgfb => basis_parameter(jkind)%npgf
               nsetb = basis_parameter(jkind)%nset
               zetb => basis_parameter(jkind)%zet
               nsgfb => basis_parameter(jkind)%nsgf
               sphi_b_ext => basis_parameter(jkind)%sphi_ext(:, :, :, :)
               nsgfl_b => basis_parameter(jkind)%nsgfl
               sphi_b_u1 = UBOUND(sphi_b_ext, 1)
               sphi_b_u2 = UBOUND(sphi_b_ext, 2)
               sphi_b_u3 = UBOUND(sphi_b_ext, 3)

               DO i_list_kl = 1, list_kl%n_element
                  katom = list_kl%elements(i_list_kl)%pair(1)
                  latom = list_kl%elements(i_list_kl)%pair(2)

                  IF (.NOT. (katom + latom <= iatom + jatom)) CYCLE
                  IF (((iatom + jatom) == (katom + latom)) .AND. (katom < iatom)) CYCLE
                  i_set_list_kl_start = list_kl%elements(i_list_kl)%set_bounds(1)
                  i_set_list_kl_stop = list_kl%elements(i_list_kl)%set_bounds(2)
                  kkind = list_kl%elements(i_list_kl)%kind_pair(1)
                  lkind = list_kl%elements(i_list_kl)%kind_pair(2)
                  rc = list_kl%elements(i_list_kl)%r1
                  rd = list_kl%elements(i_list_kl)%r2
                  rcd2 = list_kl%elements(i_list_kl)%dist2

                  IF (do_p_screening) THEN
                     pmax_atom = MAX(shm_pmax_atom(katom, iatom), &
                                     shm_pmax_atom(latom, jatom), &
                                     shm_pmax_atom(latom, iatom), &
                                     shm_pmax_atom(katom, jatom))
                  ELSE
                     pmax_atom = 0.0_dp
                  END IF

                  screen_kind_ij = screen_coeffs_kind(jkind, ikind)%x(1)*rab2 + &
                                   screen_coeffs_kind(jkind, ikind)%x(2)
                  screen_kind_kl = screen_coeffs_kind(lkind, kkind)%x(1)*rcd2 + &
                                   screen_coeffs_kind(lkind, kkind)%x(2)

                  IF (screen_kind_ij + screen_kind_kl + pmax_atom < log10_eps_schwarz) CYCLE

                  !! we want to be consistent with the KS matrix. If none of the atomic indices
                  !! is associated cycle
                  IF (.NOT. (shm_is_assoc_atomic_block(latom, iatom) >= 1 .AND. &
                             shm_is_assoc_atomic_block(katom, iatom) >= 1 .AND. &
                             shm_is_assoc_atomic_block(katom, jatom) >= 1 .AND. &
                             shm_is_assoc_atomic_block(latom, jatom) >= 1)) CYCLE

                  !! calculate symmetry_factor according to degeneracy of atomic quartet
                  symm_fac = 0.5_dp
                  IF (iatom == jatom) symm_fac = symm_fac*2.0_dp
                  IF (katom == latom) symm_fac = symm_fac*2.0_dp
                  IF (iatom == katom .AND. jatom == latom .AND. iatom /= jatom .AND. katom /= latom) symm_fac = symm_fac*2.0_dp
                  IF (iatom == katom .AND. iatom == jatom .AND. katom == latom) symm_fac = symm_fac*2.0_dp
                  symm_fac = 1.0_dp/symm_fac

                  lc_max => basis_parameter(kkind)%lmax
                  lc_min => basis_parameter(kkind)%lmin
                  npgfc => basis_parameter(kkind)%npgf
                  zetc => basis_parameter(kkind)%zet
                  nsgfc => basis_parameter(kkind)%nsgf
                  sphi_c_ext => basis_parameter(kkind)%sphi_ext(:, :, :, :)
                  nsgfl_c => basis_parameter(kkind)%nsgfl
                  sphi_c_u1 = UBOUND(sphi_c_ext, 1)
                  sphi_c_u2 = UBOUND(sphi_c_ext, 2)
                  sphi_c_u3 = UBOUND(sphi_c_ext, 3)

                  ld_max => basis_parameter(lkind)%lmax
                  ld_min => basis_parameter(lkind)%lmin
                  npgfd => basis_parameter(lkind)%npgf
                  zetd => basis_parameter(lkind)%zet
                  nsgfd => basis_parameter(lkind)%nsgf
                  sphi_d_ext => basis_parameter(lkind)%sphi_ext(:, :, :, :)
                  nsgfl_d => basis_parameter(lkind)%nsgfl
                  sphi_d_u1 = UBOUND(sphi_d_ext, 1)
                  sphi_d_u2 = UBOUND(sphi_d_ext, 2)
                  sphi_d_u3 = UBOUND(sphi_d_ext, 3)

                  ! Note: shm_atomic_block_offset is already symmetric
                  ! see get_atomic_block_maps in hfx_communication.F
                  atomic_offset_bd = shm_atomic_block_offset(jatom, latom)
                  atomic_offset_bc = shm_atomic_block_offset(jatom, katom)
                  atomic_offset_ad = shm_atomic_block_offset(iatom, latom)
                  atomic_offset_ac = shm_atomic_block_offset(iatom, katom)

                  IF (jatom < latom) THEN
                     offset_bd_set => shm_set_offset(:, :, lkind, jkind)
                  ELSE
                     offset_bd_set => shm_set_offset(:, :, jkind, lkind)
                  END IF
                  IF (jatom < katom) THEN
                     offset_bc_set => shm_set_offset(:, :, kkind, jkind)
                  ELSE
                     offset_bc_set => shm_set_offset(:, :, jkind, kkind)
                  END IF
                  IF (iatom < latom) THEN
                     offset_ad_set => shm_set_offset(:, :, lkind, ikind)
                  ELSE
                     offset_ad_set => shm_set_offset(:, :, ikind, lkind)
                  END IF
                  IF (iatom < katom) THEN
                     offset_ac_set => shm_set_offset(:, :, kkind, ikind)
                  ELSE
                     offset_ac_set => shm_set_offset(:, :, ikind, kkind)
                  END IF

                  IF (do_p_screening) THEN
                     swap_id = 0
                     kind_kind_idx = INT(get_1D_idx(kkind, ikind, INT(nkind, int_8)))
                     IF (ikind >= kkind) THEN
                        ptr_p_1 => shm_initial_p(kind_kind_idx)%p_kind(:, :, &
                                                                       actual_x_data%map_atom_to_kind_atom(katom), &
                                                                       actual_x_data%map_atom_to_kind_atom(iatom))
                     ELSE
                        ptr_p_1 => shm_initial_p(kind_kind_idx)%p_kind(:, :, &
                                                                       actual_x_data%map_atom_to_kind_atom(iatom), &
                                                                       actual_x_data%map_atom_to_kind_atom(katom))
                        swap_id = swap_id + 1
                     END IF
                     kind_kind_idx = INT(get_1D_idx(lkind, jkind, INT(nkind, int_8)))
                     IF (jkind >= lkind) THEN
                        ptr_p_2 => shm_initial_p(kind_kind_idx)%p_kind(:, :, &
                                                                       actual_x_data%map_atom_to_kind_atom(latom), &
                                                                       actual_x_data%map_atom_to_kind_atom(jatom))
                     ELSE
                        ptr_p_2 => shm_initial_p(kind_kind_idx)%p_kind(:, :, &
                                                                       actual_x_data%map_atom_to_kind_atom(jatom), &
                                                                       actual_x_data%map_atom_to_kind_atom(latom))
                        swap_id = swap_id + 2
                     END IF
                     kind_kind_idx = INT(get_1D_idx(lkind, ikind, INT(nkind, int_8)))
                     IF (ikind >= lkind) THEN
                        ptr_p_3 => shm_initial_p(kind_kind_idx)%p_kind(:, :, &
                                                                       actual_x_data%map_atom_to_kind_atom(latom), &
                                                                       actual_x_data%map_atom_to_kind_atom(iatom))
                     ELSE
                        ptr_p_3 => shm_initial_p(kind_kind_idx)%p_kind(:, :, &
                                                                       actual_x_data%map_atom_to_kind_atom(iatom), &
                                                                       actual_x_data%map_atom_to_kind_atom(latom))
                        swap_id = swap_id + 4
                     END IF
                     kind_kind_idx = INT(get_1D_idx(kkind, jkind, INT(nkind, int_8)))
                     IF (jkind >= kkind) THEN
                        ptr_p_4 => shm_initial_p(kind_kind_idx)%p_kind(:, :, &
                                                                       actual_x_data%map_atom_to_kind_atom(katom), &
                                                                       actual_x_data%map_atom_to_kind_atom(jatom))
                     ELSE
                        ptr_p_4 => shm_initial_p(kind_kind_idx)%p_kind(:, :, &
                                                                       actual_x_data%map_atom_to_kind_atom(jatom), &
                                                                       actual_x_data%map_atom_to_kind_atom(katom))
                        swap_id = swap_id + 8
                     END IF
                  END IF

                  !! At this stage, check for memory used in compression
                  IF (my_geo_change) THEN
                     IF (.NOT. memory_parameter%do_all_on_the_fly) THEN
                        ! ** We know the maximum amount of integrals that we can store per MPI-process
                        ! ** Now we need to sum the current memory usage among all openMP threads
                        ! ** We can just read what is currently stored on the corresponding x_data type
                        ! ** If this is thread i and it tries to read the data from thread j, that is
                        ! ** currently writing that data, we just dont care, because the possible error
                        ! ** is of the order of CACHE_SIZE
                        mem_compression_counter = 0
                        DO i = 1, n_threads
!$OMP                   ATOMIC READ
                           tmp_i4 = x_data(irep, i)%memory_parameter%actual_memory_usage
                           mem_compression_counter = mem_compression_counter + &
                                                     tmp_i4*memory_parameter%cache_size
                        END DO
                        IF (mem_compression_counter > memory_parameter%max_compression_counter) THEN
                           buffer_overflow = .TRUE.
                           IF (do_dynamic_load_balancing) THEN
                              distribution_energy%ram_counter = counter
                           ELSE
                              memory_parameter%ram_counter = counter
                           END IF
                        ELSE
                           counter = counter + 1
                           buffer_overflow = .FALSE.
                        END IF
                     END IF
                  ELSE
                     IF (.NOT. memory_parameter%do_all_on_the_fly) THEN
                        IF (do_dynamic_load_balancing) THEN
                           IF (distribution_energy%ram_counter == counter) THEN
                              buffer_overflow = .TRUE.
                           ELSE
                              counter = counter + 1
                              buffer_overflow = .FALSE.
                           END IF

                        ELSE
                           IF (memory_parameter%ram_counter == counter) THEN
                              buffer_overflow = .TRUE.
                           ELSE
                              counter = counter + 1
                              buffer_overflow = .FALSE.
                           END IF
                        END IF
                     END IF
                  END IF

                  IF (buffer_overflow .AND. do_disk_storage) THEN
                     use_disk_storage = .TRUE.
                     buffer_overflow = .FALSE.
                  END IF

                  IF (use_disk_storage) THEN
!$OMP               ATOMIC READ
                     tmp_i4 = memory_parameter%actual_memory_usage_disk
                     mem_compression_counter_disk = tmp_i4*memory_parameter%cache_size
                     IF (mem_compression_counter_disk > memory_parameter%max_compression_counter_disk) THEN
                        buffer_overflow = .TRUE.
                        use_disk_storage = .FALSE.
                     END IF
                  END IF

                  DO i_set_list_ij = i_set_list_ij_start, i_set_list_ij_stop
                     iset = set_list_ij(i_set_list_ij)%pair(1)
                     jset = set_list_ij(i_set_list_ij)%pair(2)

                     ncob = npgfb(jset)*ncoset(lb_max(jset))
                     max_val1 = screen_coeffs_set(jset, iset, jkind, ikind)%x(1)*rab2 + &
                                screen_coeffs_set(jset, iset, jkind, ikind)%x(2)

                     IF (max_val1 + screen_kind_kl + pmax_atom < log10_eps_schwarz) CYCLE

                     DO i_set_list_kl = i_set_list_kl_start, i_set_list_kl_stop
                        kset = set_list_kl(i_set_list_kl)%pair(1)
                        lset = set_list_kl(i_set_list_kl)%pair(2)

                        max_val2_set = (screen_coeffs_set(lset, kset, lkind, kkind)%x(1)*rcd2 + &
                                        screen_coeffs_set(lset, kset, lkind, kkind)%x(2))
                        max_val2 = max_val1 + max_val2_set

                        !! Near field screening
                        IF (max_val2 + pmax_atom < log10_eps_schwarz) CYCLE
                        !! get max_vals if we screen on initial density
                        IF (do_p_screening) THEN
                           CALL get_pmax_val(ptr_p_1, ptr_p_2, ptr_p_3, ptr_p_4, &
                                             iset, jset, kset, lset, &
                                             pmax_entry, swap_id)
                        ELSE
                           pmax_entry = 0.0_dp
                        END IF
                        log10_pmax = pmax_entry
                        max_val2 = max_val2 + log10_pmax
                        IF (max_val2 < log10_eps_schwarz) CYCLE
                        pmax_entry = EXP(log10_pmax*ln_10)

                        ! libGint can only run in direct mode at the moment
                        ! so there is no need to check the buffers
                        if (use_libGint) then
                           tmp_screen_pgf1 => screen_coeffs_pgf(:, :, jset, iset, jkind, ikind)
                           tmp_screen_pgf2 => screen_coeffs_pgf(:, :, lset, kset, lkind, kkind)
                           ! TODO a more modern approach in which the call is more like
                           ! call coulom_4_gpu( HFX_data, iset, jset, kset, lset )
                           call libGint_coulomb4( &
                              iatom, jatom, katom, latom, iset, jset, kset, lset, &
                              ra, rb, rc, rd, &
                              npgfa(iset), npgfb(jset), npgfc(kset), npgfd(lset), &
                              potential_parameter, &
                              screen_coeffs_set(jset, iset, jkind, ikind)%x, &
                              screen_coeffs_set(lset, kset, lkind, kkind)%x, &
                              log10_pmax, log10_eps_schwarz, &
                              tmp_screen_pgf1, tmp_screen_pgf2, &
                              actual_x_data%neighbor_cells, cell, do_periodic, screened)

                           if (.not. screened) then

                              ! TODO a more modern approach in which the call is more like
                              ! call update_fock_matrix_gpu( HFX_data, iset, jset, kset, lset )
                              call libGint_update_fock_matrix( &
                                 symm_fac, &
                                 iatom, jatom, katom, latom, &
                                 iset, jset, kset, lset, &
                                 atomic_offset_ac, atomic_offset_ad, atomic_offset_bc, atomic_offset_bd, &
                                 offset_ac_set, offset_ad_set, offset_bc_set, offset_bd_set, &
                                 nsgfa(iset), nsgfb(jset), nsgfc(kset), nsgfd(lset), &
                                 la_min(iset), la_max(iset), lb_min(jset), lb_max(jset), &
                                 lc_min(kset), lc_max(kset), ld_min(lset), ld_max(lset), &
                                 nsgfl_a, nsgfl_b, nsgfl_c, nsgfl_d)

                           end if
                        end if
                        ! Run using libint as integral engine
                        if_use_libint: if (use_libint) then
                           !! store current number of integrals, update total number and number of integrals in buffer
                           current_counter = nsgfa(iset)*nsgfb(jset)*nsgfc(kset)*nsgfd(lset)
                           IF (buffer_overflow) THEN
                              neris_onthefly = neris_onthefly + current_counter
                           END IF

                           !! Get integrals from buffer and update Kohn-Sham matrix
                           IF (.NOT. buffer_overflow .AND. .NOT. my_geo_change) THEN
                              nints = current_counter
                              IF (.NOT. use_disk_storage) THEN
                                 CALL hfx_get_single_cache_element( &
                                    estimate_to_store_int, 6, &
                                    maxval_cache, maxval_container, memory_parameter%actual_memory_usage, &
                                    use_disk_storage)
                              ELSE
                                 CALL hfx_get_single_cache_element( &
                                    estimate_to_store_int, 6, &
                                    maxval_cache_disk, maxval_container_disk, memory_parameter%actual_memory_usage_disk, &
                                    use_disk_storage)
                              END IF
                              spherical_estimate = SET_EXPONENT(1.0_dp, estimate_to_store_int + 1)
                              IF (spherical_estimate*pmax_entry < eps_schwarz) CYCLE
                              nbits = EXPONENT(ANINT(spherical_estimate*pmax_entry/eps_storage)) + 1
                              buffer_left = nints
                              buffer_start = 1
                              IF (.NOT. use_disk_storage) THEN
                                 neris_incore = neris_incore + INT(nints, int_8)
                              ELSE
                                 neris_disk = neris_disk + INT(nints, int_8)
                              END IF
                              DO WHILE (buffer_left > 0)
                                 buffer_size = MIN(buffer_left, cache_size)
                                 IF (.NOT. use_disk_storage) THEN
                                    CALL hfx_get_mult_cache_elements(primitive_integrals(buffer_start), &
                                                                     buffer_size, nbits, &
                                                                     integral_caches(nbits), &
                                                                     integral_containers(nbits), &
                                                                     eps_storage, pmax_entry, &
                                                                     memory_parameter%actual_memory_usage, &
                                                                     use_disk_storage)
                                 ELSE
                                    CALL hfx_get_mult_cache_elements(primitive_integrals(buffer_start), &
                                                                     buffer_size, nbits, &
                                                                     integral_caches_disk(nbits), &
                                                                     integral_containers_disk(nbits), &
                                                                     eps_storage, pmax_entry, &
                                                                     memory_parameter%actual_memory_usage_disk, &
                                                                     use_disk_storage)
                                 END IF
                                 buffer_left = buffer_left - buffer_size
                                 buffer_start = buffer_start + buffer_size
                              END DO
                           END IF
                           !! Calculate integrals if we run out of buffer or the geometry did change
                           IF (my_geo_change .OR. buffer_overflow) THEN
                              sphi_a_ext_set => sphi_a_ext(:, :, :, iset)
                              sphi_b_ext_set => sphi_b_ext(:, :, :, jset)
                              sphi_c_ext_set => sphi_c_ext(:, :, :, kset)
                              sphi_d_ext_set => sphi_d_ext(:, :, :, lset)

                              max_contraction_val = max_contraction(iset, iatom)* &
                                                    max_contraction(jset, jatom)* &
                                                    max_contraction(kset, katom)* &
                                                    max_contraction(lset, latom)*pmax_entry
                              tmp_R_1 => radii_pgf(:, :, jset, iset, jkind, ikind)
                              tmp_R_2 => radii_pgf(:, :, lset, kset, lkind, kkind)
                              tmp_screen_pgf1 => screen_coeffs_pgf(:, :, jset, iset, jkind, ikind)
                              tmp_screen_pgf2 => screen_coeffs_pgf(:, :, lset, kset, lkind, kkind)

                              CALL coulomb4(actual_x_data%eri4_context, ra, rb, rc, rd, &
                                            npgfa(iset), npgfb(jset), npgfc(kset), npgfd(lset), &
                                            la_min(iset), la_max(iset), lb_min(jset), lb_max(jset), &
                                            lc_min(kset), lc_max(kset), ld_min(lset), ld_max(lset), &
                                            nsgfa(iset), nsgfb(jset), nsgfc(kset), nsgfd(lset), &
                                            sphi_a_u1, sphi_a_u2, sphi_a_u3, &
                                            sphi_b_u1, sphi_b_u2, sphi_b_u3, &
                                            sphi_c_u1, sphi_c_u2, sphi_c_u3, &
                                            sphi_d_u1, sphi_d_u2, sphi_d_u3, &
                                            zeta(1:npgfa(iset), iset), zetb(1:npgfb(jset), jset), &
                                            zetc(1:npgfc(kset), kset), zetd(1:npgfd(lset), lset), &
                                            primitive_integrals, &
                                            potential_parameter, &
                                            actual_x_data%neighbor_cells, screen_coeffs_set(jset, iset, jkind, ikind)%x, &
                                            screen_coeffs_set(lset, kset, lkind, kkind)%x, eps_schwarz, &
                                            max_contraction_val, cartesian_estimate, cell, neris_tmp, &
                                            log10_pmax, log10_eps_schwarz, &
                                            tmp_R_1, tmp_R_2, tmp_screen_pgf1, tmp_screen_pgf2, &
                                            pgf_list_ij, pgf_list_kl, nsgfl_a(:, iset), nsgfl_b(:, jset), &
                                            nsgfl_c(:, kset), nsgfl_d(:, lset), &
                                            sphi_a_ext_set, &
                                            sphi_b_ext_set, &
                                            sphi_c_ext_set, &
                                            sphi_d_ext_set, &
                                            ee_work2, ee_buffer1, ee_buffer2, ee_primitives_tmp, &
                                            nimages, do_periodic, &
                                            [iatom, jatom, katom, latom, iset, jset, kset, lset])

                              nints = nsgfa(iset)*nsgfb(jset)*nsgfc(kset)*nsgfd(lset)
                              neris_total = neris_total + nints
                              nprim_ints = nprim_ints + neris_tmp

                              !! Compress the array for storage
                              spherical_estimate = 0.0_dp
                              IF (cartesian_estimate /= 0.0_dp) THEN
                                 DO i = 1, nints
                                    spherical_estimate = MAX(spherical_estimate, ABS(primitive_integrals(i)))
                                 END DO
                              ELSE IF (buffer_overflow) THEN
                                 CYCLE
                              END IF

                              IF (spherical_estimate == 0.0_dp) spherical_estimate = TINY(spherical_estimate)
                              estimate_to_store_int = EXPONENT(spherical_estimate)
                              estimate_to_store_int = MAX(estimate_to_store_int, -15_int_8)

                              IF (.NOT. buffer_overflow .AND. my_geo_change) THEN
                                 IF (.NOT. use_disk_storage) THEN
                                    CALL hfx_add_single_cache_element( &
                                       estimate_to_store_int, 6, &
                                       maxval_cache, maxval_container, memory_parameter%actual_memory_usage, &
                                       use_disk_storage, max_val_memory)
                                 ELSE
                                    CALL hfx_add_single_cache_element( &
                                       estimate_to_store_int, 6, &
                                       maxval_cache_disk, maxval_container_disk, memory_parameter%actual_memory_usage_disk, &
                                       use_disk_storage)
                                 END IF
                              END IF
                              spherical_estimate = SET_EXPONENT(1.0_dp, estimate_to_store_int + 1)
                              IF (spherical_estimate*pmax_entry < eps_schwarz) CYCLE
                              IF (.NOT. buffer_overflow) THEN
                                 nbits = EXPONENT(ANINT(spherical_estimate*pmax_entry/eps_storage)) + 1

                                 ! In case of a tight eps_storage threshold the number of significant
                                 ! bits in the integer number NINT(value*pmax_entry/eps_storage) may
                                 ! exceed the width of the storage element. As the compression algorithm
                                 ! is designed for IEEE 754 double precision numbers, a 64-bit signed
                                 ! integer variable which is used to store the result of this float-to-
                                 ! integer conversion (we have no wish to use more memory for storing
                                 ! compressed ERIs than it is needed for uncompressed ERIs) may overflow.
                                 ! Abort with a meaningful message when it happens.
                                 !
                                 ! The magic number 63 stands for the number of magnitude bits
                                 ! (64 bits minus one sign bit).
                                 IF (nbits > 63) THEN
                                    WRITE (eps_schwarz_min_str, '(ES10.3E2)') &
                                       spherical_estimate*pmax_entry/ &
                                       (SET_EXPONENT(1.0_dp, 63)*memory_parameter%eps_storage_scaling)

                                    WRITE (eps_scaling_str, '(ES10.3E2)') &
                                       spherical_estimate*pmax_entry/(SET_EXPONENT(1.0_dp, 63)*eps_schwarz)

                                    CALL cp_abort(__LOCATION__, &
                                                  "Overflow during ERI's compression. Please use a larger "// &
                                                  "EPS_SCHWARZ threshold (above "//TRIM(ADJUSTL(eps_schwarz_min_str))// &
                                                  ") or increase the EPS_STORAGE_SCALING factor above "// &
                                                  TRIM(ADJUSTL(eps_scaling_str))//".")
                                 END IF

                                 buffer_left = nints
                                 buffer_start = 1
                                 IF (.NOT. use_disk_storage) THEN
                                    neris_incore = neris_incore + INT(nints, int_8)
                                 ELSE
                                    neris_disk = neris_disk + INT(nints, int_8)
                                 END IF
                                 DO WHILE (buffer_left > 0)
                                    buffer_size = MIN(buffer_left, CACHE_SIZE)
                                    IF (.NOT. use_disk_storage) THEN
                                       CALL hfx_add_mult_cache_elements(primitive_integrals(buffer_start), &
                                                                        buffer_size, nbits, &
                                                                        integral_caches(nbits), &
                                                                        integral_containers(nbits), &
                                                                        eps_storage, pmax_entry, &
                                                                        memory_parameter%actual_memory_usage, &
                                                                        use_disk_storage)
                                    ELSE
                                       CALL hfx_add_mult_cache_elements(primitive_integrals(buffer_start), &
                                                                        buffer_size, nbits, &
                                                                        integral_caches_disk(nbits), &
                                                                        integral_containers_disk(nbits), &
                                                                        eps_storage, pmax_entry, &
                                                                        memory_parameter%actual_memory_usage_disk, &
                                                                        use_disk_storage)
                                    END IF
                                    buffer_left = buffer_left - buffer_size
                                    buffer_start = buffer_start + buffer_size
                                 END DO
                              ELSE
                                 !! In order to be consistent with in-core part, round all the eris wrt. eps_schwarz
                                 DO i = 1, nints
                                    primitive_integrals(i) = primitive_integrals(i)*pmax_entry
                                    IF (ABS(primitive_integrals(i)) > eps_storage) THEN
                                       primitive_integrals(i) = ANINT(primitive_integrals(i)/eps_storage, dp)*eps_storage/pmax_entry
                                    ELSE
                                       primitive_integrals(i) = 0.0_dp
                                    END IF
                                 END DO
                              END IF
                              IF (cartesian_estimate == 0.0_dp) CYCLE
                           END IF
                           !!!  DEBUG, print out primitive integrals and indices. Only works serial no OMP  !!!
                           IF (.FALSE.) THEN
                              CALL print_integrals( &
                                 iatom, jatom, katom, latom, shm_set_offset, shm_atomic_block_offset, &
                                 iset, jset, kset, lset, nsgfa(iset), nsgfb(jset), nsgfc(kset), nsgfd(lset), primitive_integrals)
                           END IF
                           IF (.NOT. is_anti_symmetric) THEN
                              !! Update Kohn-Sham matrix
                              CALL update_fock_matrix( &
                                 nsgfa(iset), nsgfb(jset), nsgfc(kset), nsgfd(lset), &
                                 fac, symm_fac, full_density_alpha(:, 1), full_ks_alpha(:, 1), &
                                 primitive_integrals, pbd_buf, pbc_buf, pad_buf, pac_buf, kbd_buf, &
                                 kbc_buf, kad_buf, kac_buf, iatom, jatom, katom, latom, &
                                 iset, jset, kset, lset, offset_bd_set, offset_bc_set, offset_ad_set, offset_ac_set, &
                                 atomic_offset_bd, atomic_offset_bc, atomic_offset_ad, atomic_offset_ac)
                              IF (.NOT. treat_lsd_in_core) THEN
                                 IF (my_nspins == 2) THEN
                                    CALL update_fock_matrix( &
                                       nsgfa(iset), nsgfb(jset), nsgfc(kset), nsgfd(lset), &
                                       fac, symm_fac, full_density_beta(:, 1), full_ks_beta(:, 1), &
                                       primitive_integrals, pbd_buf, pbc_buf, pad_buf, pac_buf, kbd_buf, &
                                       kbc_buf, kad_buf, kac_buf, iatom, jatom, katom, latom, &
                                       iset, jset, kset, lset, offset_bd_set, offset_bc_set, offset_ad_set, offset_ac_set, &
                                       atomic_offset_bd, atomic_offset_bc, atomic_offset_ad, atomic_offset_ac)
                                 END IF
                              END IF
                           ELSE
                              !! Update Kohn-Sham matrix
                              CALL update_fock_matrix_as( &
                                 nsgfa(iset), nsgfb(jset), nsgfc(kset), nsgfd(lset), &
                                 fac, symm_fac, full_density_alpha(:, 1), full_ks_alpha(:, 1), &
                                 primitive_integrals, pbd_buf, pbc_buf, pad_buf, pac_buf, kbd_buf, &
                                 kbc_buf, kad_buf, kac_buf, iatom, jatom, katom, latom, &
                                 iset, jset, kset, lset, offset_bd_set, offset_bc_set, offset_ad_set, offset_ac_set, &
                                 atomic_offset_bd, atomic_offset_bc, atomic_offset_ad, atomic_offset_ac)
                              IF (.NOT. treat_lsd_in_core) THEN
                                 IF (my_nspins == 2) THEN
                                    CALL update_fock_matrix_as( &
                                       nsgfa(iset), nsgfb(jset), nsgfc(kset), nsgfd(lset), &
                                       fac, symm_fac, full_density_beta(:, 1), full_ks_beta(:, 1), &
                                       primitive_integrals, pbd_buf, pbc_buf, pad_buf, pac_buf, kbd_buf, &
                                       kbc_buf, kad_buf, kac_buf, iatom, jatom, katom, latom, &
                                       iset, jset, kset, lset, offset_bd_set, offset_bc_set, offset_ad_set, offset_ac_set, &
                                       atomic_offset_bd, atomic_offset_bc, atomic_offset_ad, atomic_offset_ac)
                                 END IF
                              END IF
                           END IF
                        END IF if_use_libint
                     END DO ! i_set_list_kl
                  END DO ! i_set_list_ij
                  IF (do_disk_storage) THEN
                     buffer_overflow = .TRUE.
                  END IF
               END DO !i_list_ij
            END DO !i_list_kl
         END DO atomic_blocks
         bintime_stop = m_walltime()
         IF (my_geo_change) THEN
            distribution_energy%time_first_scf = bintime_stop - bintime_start
         ELSE
            distribution_energy%time_other_scf = &
               distribution_energy%time_other_scf + bintime_stop - bintime_start
         END IF
!$OMP MASTER
         CALL timestop(handle_bin)
!$OMP END MASTER
      END DO !bin

      !!!
      ! IF running both libint and libGint, uses the values from libint to check libGint values
      IF (use_libGint .and. use_libint) THEN
         ! barrier needed after allocate  full_ks_alpha(beta)_from_gpu before libGint get K
         ! to feed libgint a valid position for full_ks_alpha(beta)_from_gpu
         ALLOCATE (full_ks_alpha_from_gpu, Mold=full_ks_alpha)
         !$OMP BARRIER
         IF (use_only_alpha_spin) THEN
            call libGint_get_fock_matrix(full_ks_alpha_from_gpu)
         ELSE
            ALLOCATE (full_ks_beta_from_gpu, Mold=full_ks_beta)
            !$OMP BARRIER
            CALL libGint_get_fock_matrix(full_ks_alpha_from_gpu, full_ks_beta_from_gpu)
         END IF

         !$OMP BARRIER
         !$omp single
         max_abs_delta_KS = 0.0_dp
         DO i = 1, SIZE(full_ks_alpha)
            max_abs_delta_KS = MAX(max_abs_delta_ks, ABS(full_ks_alpha(i, 1) - full_ks_alpha_from_gpu(i, 1)))
         END DO
         IF (iw > 0) THEN
            WRITE (UNIT=iw, FMT=*) " ------------------------------------ "
            WRITE (UNIT=iw, FMT=*) " | rank ", para_env%mepos
            WRITE (UNIT=iw, FMT=*) " |  max abs dif: ", max_abs_delta_KS
            WRITE (UNIT=iw, FMT=*) " ------------------------------------ "
         END IF

         ! Print all F if delta is too large or (suspiciously) too small
         IF (iw > 0) THEN
            if (max_abs_delta_KS > 100.0_dp*eps_schwarz .or. max_abs_delta_KS < 1.0E-20_dp) THEN
               WRITE (UNIT=iw, FMT=*) " K from CPU  |  K from GPU  |  Delta | Ratio "
               DO i = 1, SIZE(full_ks_alpha)
                  write (UNIT=iw, FMT=*) i, full_ks_alpha(i, 1), full_ks_alpha_from_gpu(i, 1), &
                     full_ks_alpha(i, 1) - full_ks_alpha_from_gpu(i, 1), &
                     full_ks_alpha(i, 1)/full_ks_alpha_from_gpu(i, 1)
               END DO
            END IF
         END IF

         IF (.NOT. use_only_alpha_spin) THEN
            max_abs_delta_KS = 0.0_dp
            DO i = 1, size(full_ks_beta)
               max_abs_delta_KS = max(max_abs_delta_ks, abs(full_ks_beta(i, 1) - full_ks_beta_from_gpu(i, 1)))
            END DO
            IF (iw > 0) THEN
               WRITE (UNIT=iw, FMT=*) " ------------------------------------ "
               WRITE (UNIT=iw, FMT=*) " | rank ", para_env%mepos
               WRITE (UNIT=iw, FMT=*) " |  max abs dif B: ", max_abs_delta_KS
               WRITE (UNIT=iw, FMT=*) " ------------------------------------ "
            END IF

            ! Print all F if delta is too large or (suspiciously) too small
            IF (max_abs_delta_KS > 100.0_dp*eps_schwarz .or. max_abs_delta_KS < 1.0E-18_dp) THEN
               IF (iw > 0) THEN
                  WRITE (UNIT=iw, FMT=*) " BETA K from CPU  |  K from GPU  |  Delta | Ratio "
                  DO i = 1, size(full_ks_beta)
                     WRITE (UNIT=iw, FMT=*) i, full_ks_beta(i, 1), full_ks_beta_from_gpu(i, 1), &
                        full_ks_beta(i, 1) - full_ks_beta_from_gpu(i, 1), &
                        full_ks_beta(i, 1)/full_ks_beta_from_gpu(i, 1)
                  END DO
               END IF
            END IF
         END IF
         !$omp end single
      END IF

      ! Copy the KS matrix from device to host.
      IF (use_libGint .AND. (.NOT. use_libint)) THEN
         IF (use_only_alpha_spin) THEN
            CALL libGint_get_fock_matrix(full_ks_alpha)
         ELSE
            CALL libGint_get_fock_matrix(full_ks_alpha, full_ks_beta)
         END IF
      END IF

!$OMP MASTER
      logger => cp_get_default_logger()
      do_print_load_balance_info = .FALSE.
      do_print_load_balance_info = BTEST(cp_print_key_should_output(logger%iter_info, hfx_section, &
                                                                    "LOAD_BALANCE%PRINT/LOAD_BALANCE_INFO"), cp_p_file)
!$OMP END MASTER
!$OMP BARRIER
      IF (do_print_load_balance_info) THEN
         iw = -1
!$OMP MASTER
         iw = cp_print_key_unit_nr(logger, hfx_section, "LOAD_BALANCE%PRINT/LOAD_BALANCE_INFO", &
                                   extension=".scfLog")
!$OMP END MASTER

         CALL collect_load_balance_info(para_env, actual_x_data, iw, n_threads, i_thread, &
                                        hfx_do_eval_energy)

!$OMP MASTER
         CALL cp_print_key_finished_output(iw, logger, hfx_section, &
                                           "LOAD_BALANCE%PRINT/LOAD_BALANCE_INFO")
!$OMP END MASTER
      END IF

!$OMP BARRIER
!$OMP MASTER
      CALL m_memory(memsize_after)
!$OMP END MASTER
!$OMP BARRIER

      DEALLOCATE (primitive_integrals)
!$OMP BARRIER
      !! Get some number about ERIS
!$OMP ATOMIC
      shm_neris_total = shm_neris_total + neris_total
!$OMP ATOMIC
      shm_neris_onthefly = shm_neris_onthefly + neris_onthefly
!$OMP ATOMIC
      shm_nprim_ints = shm_nprim_ints + nprim_ints

      storage_counter_integrals = memory_parameter%actual_memory_usage* &
                                  memory_parameter%cache_size
      stor_count_int_disk = memory_parameter%actual_memory_usage_disk* &
                            memory_parameter%cache_size
      stor_count_max_val = max_val_memory*memory_parameter%cache_size
!$OMP ATOMIC
      shm_storage_counter_integrals = shm_storage_counter_integrals + storage_counter_integrals
!$OMP ATOMIC
      shm_stor_count_int_disk = shm_stor_count_int_disk + stor_count_int_disk
!$OMP ATOMIC
      shm_neris_incore = shm_neris_incore + neris_incore
!$OMP ATOMIC
      shm_neris_disk = shm_neris_disk + neris_disk
!$OMP ATOMIC
      shm_stor_count_max_val = shm_stor_count_max_val + stor_count_max_val
!$OMP BARRIER

      ! ** Calculate how much memory has already been used (might be needed for in-core forces
!$OMP MASTER
      shm_mem_compression_counter = 0
      DO i = 1, n_threads
!$OMP       ATOMIC READ
         tmp_i4 = x_data(irep, i)%memory_parameter%actual_memory_usage
         shm_mem_compression_counter = shm_mem_compression_counter + &
                                       tmp_i4*memory_parameter%cache_size
      END DO
!$OMP END MASTER
!$OMP BARRIER
      actual_x_data%memory_parameter%final_comp_counter_energy = shm_mem_compression_counter

!$OMP MASTER
      !! Calculate the exchange energies from the Kohn-Sham matrix. Before we can go on, we have to symmetrize.
      ene_x_aa = 0.0_dp
      ene_x_bb = 0.0_dp

      mb_size_p = shm_block_offset(ncpu + 1)/1024/128
      mb_size_f = shm_block_offset(ncpu + 1)/1024/128
      IF (.NOT. treat_lsd_in_core) THEN
         IF (my_nspins == 2) THEN
            mb_size_f = mb_size_f*2
            mb_size_p = mb_size_p*2
         END IF
      END IF
      !! size of primitive_integrals(not shared)
      mb_size_buffers = INT(nsgf_max, int_8)**4*n_threads
      !! fock density buffers (not shared)
      mb_size_buffers = mb_size_buffers + INT(nsgf_max, int_8)**2*n_threads
      subtr_size_mb = subtr_size_mb + 8_int_8*nsgf_max**2*n_threads
      !! size of screening functions (shared)
      mb_size_buffers = mb_size_buffers + max_pgf**2*max_set**2*nkind**2 &
                        + max_set**2*nkind**2 &
                        + nkind**2 &
                        + max_pgf**2*max_set**2*nkind**2
      !! is_assoc (shared)
      mb_size_buffers = mb_size_buffers + natom**2
      ! ** pmax_atom (shared)
      IF (do_p_screening) THEN
         mb_size_buffers = mb_size_buffers + natom**2
      END IF
      IF (screening_parameter%do_p_screening_forces) THEN
         IF (memory_parameter%treat_forces_in_core) THEN
            mb_size_buffers = mb_size_buffers + natom**2
         END IF
      END IF
      ! ** Initial P only MAX(alpha,beta) (shared)
      IF (do_p_screening .OR. screening_parameter%do_p_screening_forces) THEN
         mb_size_buffers = mb_size_buffers + memory_parameter%size_p_screen
      END IF
      ! ** In core forces require their own initial P
      IF (screening_parameter%do_p_screening_forces) THEN
         IF (memory_parameter%treat_forces_in_core) THEN
            mb_size_buffers = mb_size_buffers + memory_parameter%size_p_screen
         END IF
      END IF

      !! mb
      mb_size_buffers = mb_size_buffers/1024/128

      afac = 1.0_dp
      IF (is_anti_symmetric) afac = -1.0_dp
      CALL timestop(handle_main)
      ene_x_aa_diag = 0.0_dp
      ene_x_bb_diag = 0.0_dp
      DO iatom = 1, natom
         ikind = kind_of(iatom)
         nseta = basis_parameter(ikind)%nset
         nsgfa => basis_parameter(ikind)%nsgf
         jatom = iatom
         jkind = kind_of(jatom)
         nsetb = basis_parameter(jkind)%nset
         nsgfb => basis_parameter(jkind)%nsgf
         act_atomic_block_offset = shm_atomic_block_offset(jatom, iatom)
         DO img = 1, nkimages
            DO iset = 1, nseta
               DO jset = 1, nsetb
                  act_set_offset = shm_set_offset(jset, iset, jkind, ikind)
                  i = act_set_offset + act_atomic_block_offset - 1
                  DO ma = 1, nsgfa(iset)
                     j = shm_set_offset(iset, jset, jkind, ikind) + act_atomic_block_offset - 1 + ma - 1
                     DO mb = 1, nsgfb(jset)
                        IF (i > j) THEN
                           full_ks_alpha(i, img) = (full_ks_alpha(i, img) + full_ks_alpha(j, img)*afac)
                           full_ks_alpha(j, img) = full_ks_alpha(i, img)*afac
                           IF (.NOT. treat_lsd_in_core .AND. my_nspins == 2) THEN
                              full_ks_beta(i, img) = (full_ks_beta(i, img) + full_ks_beta(j, img)*afac)
                              full_ks_beta(j, img) = full_ks_beta(i, img)*afac
                           END IF
                        END IF
                        ! ** For adiabatically rescaled functionals we need the energy coming from the diagonal elements
                        IF (i == j) THEN
                           ene_x_aa_diag = ene_x_aa_diag + full_ks_alpha(i, img)*full_density_alpha(i, img)
                           IF (.NOT. treat_lsd_in_core .AND. my_nspins == 2) THEN
                              ene_x_bb_diag = ene_x_bb_diag + full_ks_beta(i, img)*full_density_beta(i, img)
                           END IF
                        END IF
                        i = i + 1
                        j = j + nsgfa(iset)
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO

      CALL para_env%sync()
      afac = 1.0_dp
      IF (is_anti_symmetric) afac = 0._dp
      IF (distribute_fock_matrix) THEN
         !! Distribute the current KS-matrix to all the processes
         CALL timeset(routineN//"_dist_KS", handle_dist_ks)
         DO img = 1, nkimages
            CALL distribute_ks_matrix(para_env, full_ks_alpha(:, img), ks_matrix(ispin, img)%matrix, shm_number_of_p_entries, &
                                      shm_block_offset, kind_of, basis_parameter, &
                                      off_diag_fac=0.5_dp, diag_fac=afac)
         END DO

         NULLIFY (full_ks_alpha)
         DEALLOCATE (shm_master_x_data%full_ks_alpha)
         IF (.NOT. treat_lsd_in_core) THEN
            IF (my_nspins == 2) THEN
               DO img = 1, nkimages
                  CALL distribute_ks_matrix(para_env, full_ks_beta(:, img), ks_matrix(2, img)%matrix, shm_number_of_p_entries, &
                                            shm_block_offset, kind_of, basis_parameter, &
                                            off_diag_fac=0.5_dp, diag_fac=afac)
               END DO
               NULLIFY (full_ks_beta)
               DEALLOCATE (shm_master_x_data%full_ks_beta)
            END IF
         END IF
         CALL timestop(handle_dist_ks)
      END IF

      IF (distribute_fock_matrix) THEN
         !! ** Calculate the exchange energy
         ene_x_aa = 0.0_dp
         DO img = 1, nkimages
            CALL dbcsr_dot_threadsafe(ks_matrix(ispin, img)%matrix, rho_ao(ispin, img)%matrix, etmp)
            ene_x_aa = ene_x_aa + etmp
         END DO
         !for ADMMS, we need the exchange matrix k(d) for both spins
         IF (dft_control%do_admm) THEN
            CPASSERT(nkimages == 1)
            CALL dbcsr_copy(matrix_ks_aux_fit_hfx(ispin)%matrix, ks_matrix(ispin, 1)%matrix, &
                            name="HF exch. part of matrix_ks_aux_fit for ADMMS")
         END IF

         ene_x_bb = 0.0_dp
         IF (my_nspins == 2 .AND. .NOT. treat_lsd_in_core) THEN
            DO img = 1, nkimages
               CALL dbcsr_dot_threadsafe(ks_matrix(2, img)%matrix, rho_ao(2, img)%matrix, etmp)
               ene_x_bb = ene_x_bb + etmp
            END DO
            !for ADMMS, we need the exchange matrix k(d) for both spins
            IF (dft_control%do_admm) THEN
               CPASSERT(nkimages == 1)
               CALL dbcsr_copy(matrix_ks_aux_fit_hfx(2)%matrix, ks_matrix(2, 1)%matrix, &
                               name="HF exch. part of matrix_ks_aux_fit for ADMMS")
            END IF
         END IF

         !! Update energy type
         ehfx = 0.5_dp*(ene_x_aa + ene_x_bb)
      ELSE
         ! ** It is easier to correct the following expression by the diagonal energy contribution,
         ! ** than explicitly going throuhg the diagonal elements
         DO img = 1, nkimages
            DO pa = 1, SIZE(full_ks_alpha, 1)
               ene_x_aa = ene_x_aa + full_ks_alpha(pa, img)*full_density_alpha(pa, img)
            END DO
         END DO
         ! ** Now correct
         ene_x_aa = (ene_x_aa + ene_x_aa_diag)*0.5_dp
         IF (my_nspins == 2) THEN
            DO img = 1, nkimages
               DO pa = 1, SIZE(full_ks_beta, 1)
                  ene_x_bb = ene_x_bb + full_ks_beta(pa, img)*full_density_beta(pa, img)
               END DO
            END DO
            ! ** Now correct
            ene_x_bb = (ene_x_bb + ene_x_bb_diag)*0.5_dp
         END IF
         CALL para_env%sum(ene_x_aa)
         IF (my_nspins == 2) CALL para_env%sum(ene_x_bb)
         ehfx = 0.5_dp*(ene_x_aa + ene_x_bb)
      END IF

      !! Print some memeory information if this is the first step
      IF (my_geo_change) THEN
         tmp_i8(1:8) = [shm_storage_counter_integrals, shm_neris_onthefly, shm_neris_incore, shm_neris_disk, &
                        shm_neris_total, shm_stor_count_int_disk, shm_nprim_ints, shm_stor_count_max_val]
         CALL para_env%sum(tmp_i8)
         shm_storage_counter_integrals = tmp_i8(1)
         shm_neris_onthefly = tmp_i8(2)
         shm_neris_incore = tmp_i8(3)
         shm_neris_disk = tmp_i8(4)
         shm_neris_total = tmp_i8(5)
         shm_stor_count_int_disk = tmp_i8(6)
         shm_nprim_ints = tmp_i8(7)
         shm_stor_count_max_val = tmp_i8(8)
         CALL para_env%max(memsize_after)
         mem_eris = (shm_storage_counter_integrals + 128*1024 - 1)/1024/128
         compression_factor = REAL(shm_neris_incore, dp)/REAL(shm_storage_counter_integrals, dp)
         mem_eris_disk = (shm_stor_count_int_disk + 128*1024 - 1)/1024/128
         compression_factor_disk = REAL(shm_neris_disk, dp)/REAL(shm_stor_count_int_disk, dp)
         mem_max_val = (shm_stor_count_max_val + 128*1024 - 1)/1024/128

         IF (shm_neris_incore == 0) THEN
            mem_eris = 0
            compression_factor = 0.0_dp
         END IF
         IF (shm_neris_disk == 0) THEN
            mem_eris_disk = 0
            compression_factor_disk = 0.0_dp
         END IF

         iw = cp_print_key_unit_nr(logger, hfx_section, "HF_INFO", &
                                   extension=".scfLog")
         IF (iw > 0) THEN
            WRITE (UNIT=iw, FMT="((T3,A,T60,I21))") &
               "HFX_MEM_INFO| Number of cart. primitive ERI's calculated:      ", shm_nprim_ints

            WRITE (UNIT=iw, FMT="((T3,A,T60,I21))") &
               "HFX_MEM_INFO| Number of sph. ERI's calculated:           ", shm_neris_total

            WRITE (UNIT=iw, FMT="((T3,A,T60,I21))") &
               "HFX_MEM_INFO| Number of sph. ERI's stored in-core:        ", shm_neris_incore

            WRITE (UNIT=iw, FMT="((T3,A,T60,I21))") &
               "HFX_MEM_INFO| Number of sph. ERI's stored on disk:        ", shm_neris_disk

            WRITE (UNIT=iw, FMT="((T3,A,T60,I21))") &
               "HFX_MEM_INFO| Number of sph. ERI's calculated on the fly: ", shm_neris_onthefly

            WRITE (UNIT=iw, FMT="((T3,A,T60,I21))") &
               "HFX_MEM_INFO| Total memory consumption ERI's RAM [MiB]:            ", mem_eris

            WRITE (UNIT=iw, FMT="((T3,A,T60,I21))") &
               "HFX_MEM_INFO| Whereof max-vals [MiB]:            ", mem_max_val

            WRITE (UNIT=iw, FMT="((T3,A,T60,F21.2))") &
               "HFX_MEM_INFO| Total compression factor ERI's RAM:                  ", compression_factor

            WRITE (UNIT=iw, FMT="((T3,A,T60,I21))") &
               "HFX_MEM_INFO| Total memory consumption ERI's disk [MiB]:       ", mem_eris_disk

            WRITE (UNIT=iw, FMT="((T3,A,T60,F21.2))") &
               "HFX_MEM_INFO| Total compression factor ERI's disk:             ", compression_factor_disk

            WRITE (UNIT=iw, FMT="((T3,A,T60,I21))") &
               "HFX_MEM_INFO| Size of density/Fock matrix [MiB]:             ", 2_int_8*mb_size_p

            IF (do_periodic) THEN
               WRITE (UNIT=iw, FMT="((T3,A,T60,I21))") &
                  "HFX_MEM_INFO| Size of buffers [MiB]:             ", mb_size_buffers
               WRITE (UNIT=iw, FMT="((T3,A,T60,I21))") &
                  "HFX_MEM_INFO| Number of periodic image cells considered: ", SIZE(shm_master_x_data%neighbor_cells)
            ELSE
               WRITE (UNIT=iw, FMT="((T3,A,T60,I21))") &
                  "HFX_MEM_INFO| Size of buffers [MiB]:             ", mb_size_buffers
            END IF
            WRITE (UNIT=iw, FMT="((T3,A,T60,I21),/)") &
               "HFX_MEM_INFO| Est. max. program size after HFX  [MiB]:", memsize_after/(1024*1024)
            CALL m_flush(iw)
         END IF

         CALL cp_print_key_finished_output(iw, logger, hfx_section, &
                                           "HF_INFO")
      END IF
!$OMP END MASTER

      !! flush caches if the geometry changed
      IF (do_dynamic_load_balancing) THEN
         my_bin_size = SIZE(actual_x_data%distribution_energy)
      ELSE
         my_bin_size = 1
      END IF

      IF (my_geo_change) THEN
         IF (.NOT. memory_parameter%do_all_on_the_fly) THEN
            DO bin = 1, my_bin_size
               maxval_cache => actual_x_data%store_ints%maxval_cache(bin)
               maxval_container => actual_x_data%store_ints%maxval_container(bin)
               integral_caches => actual_x_data%store_ints%integral_caches(:, bin)
               integral_containers => actual_x_data%store_ints%integral_containers(:, bin)
               CALL hfx_flush_last_cache(bits_max_val, maxval_cache, maxval_container, memory_parameter%actual_memory_usage, &
                                         .FALSE.)
               DO i = 1, 64
                  CALL hfx_flush_last_cache(i, integral_caches(i), integral_containers(i), &
                                            memory_parameter%actual_memory_usage, .FALSE.)
               END DO
            END DO
         END IF
      END IF
      !! reset all caches except we calculate all on the fly
      IF (.NOT. memory_parameter%do_all_on_the_fly) THEN
         DO bin = 1, my_bin_size
            maxval_cache => actual_x_data%store_ints%maxval_cache(bin)
            maxval_container => actual_x_data%store_ints%maxval_container(bin)
            integral_caches => actual_x_data%store_ints%integral_caches(:, bin)
            integral_containers => actual_x_data%store_ints%integral_containers(:, bin)

            CALL hfx_reset_cache_and_container(maxval_cache, maxval_container, memory_parameter%actual_memory_usage, .FALSE.)
            DO i = 1, 64
               CALL hfx_reset_cache_and_container(integral_caches(i), integral_containers(i), &
                                                  memory_parameter%actual_memory_usage, &
                                                  .FALSE.)
            END DO
         END DO
      END IF

      !! Since the I/O routines are no thread-safe, i.e. the procedure to get the unit number, put a lock here
!$OMP CRITICAL(hfxenergy_out_critical)
      IF (do_disk_storage) THEN
         !! flush caches if the geometry changed
         IF (my_geo_change) THEN
            CALL hfx_flush_last_cache(bits_max_val, maxval_cache_disk, maxval_container_disk, &
                                      memory_parameter%actual_memory_usage_disk, .TRUE.)
            DO i = 1, 64
               CALL hfx_flush_last_cache(i, integral_caches_disk(i), integral_containers_disk(i), &
                                         memory_parameter%actual_memory_usage_disk, .TRUE.)
            END DO
         END IF
         !! reset all caches except we calculate all on the fly
         CALL hfx_reset_cache_and_container(maxval_cache_disk, maxval_container_disk, memory_parameter%actual_memory_usage_disk, &
                                            do_disk_storage)
         DO i = 1, 64
            CALL hfx_reset_cache_and_container(integral_caches_disk(i), integral_containers_disk(i), &
                                               memory_parameter%actual_memory_usage_disk, do_disk_storage)
         END DO
      END IF
!$OMP END CRITICAL(hfxenergy_out_critical)
!$OMP BARRIER
      !! Clean up
      DEALLOCATE (last_sgf_global)
!$OMP MASTER
      DEALLOCATE (full_density_alpha)
      IF (.NOT. treat_lsd_in_core) THEN
         IF (my_nspins == 2) THEN
            DEALLOCATE (full_density_beta)
         END IF
      END IF
      IF (do_dynamic_load_balancing) THEN
         DEALLOCATE (shm_master_x_data%task_list)
      END IF
!$OMP END MASTER
      DEALLOCATE (pbd_buf, pbc_buf, pad_buf, pac_buf)
      DEALLOCATE (kbd_buf, kbc_buf, kad_buf, kac_buf)
      DEALLOCATE (set_list_ij, set_list_kl)

      DO i = 1, max_pgf**2
         DEALLOCATE (pgf_list_ij(i)%image_list)
         DEALLOCATE (pgf_list_kl(i)%image_list)
      END DO

      DEALLOCATE (pgf_list_ij)
      DEALLOCATE (pgf_list_kl)

      DEALLOCATE (max_contraction, kind_of)

      DEALLOCATE (ee_work2, ee_buffer1, ee_buffer2, ee_primitives_tmp)

      DEALLOCATE (nimages)

!$OMP BARRIER
!$OMP END PARALLEL

      ! DELETE-BEFORE-PULL-REQUEST: freeze the quartet recorder after the first call.
      CALL hfx_qdump_finalize()

      CALL timestop(handle)
   END SUBROUTINE integrate_four_center

! **************************************************************************************************
!> \brief Given a 2d index pair, this function returns a 1d index pair for
!>        a symmetric upper triangle NxN matrix
!>        The compiler should inline this function, therefore it appears in
!>        several modules
!> \param i 2d index
!> \param j 2d index
!> \param N matrix size
!> \return ...
!> \par History
!>      03.2009 created [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
   PURE FUNCTION get_1D_idx(i, j, N)
      INTEGER, INTENT(IN)                                :: i, j
      INTEGER(int_8), INTENT(IN)                         :: N
      INTEGER(int_8)                                     :: get_1D_idx

      INTEGER(int_8)                                     :: min_ij

      min_ij = MIN(i, j)
      get_1D_idx = min_ij*N + MAX(i, j) - (min_ij - 1)*min_ij/2 - N

   END FUNCTION get_1D_idx

! **************************************************************************************************
!> \brief This routine prefetches density/fock matrix elements and stores them
!>        in cache friendly arrays. These buffers are then used to update the
!>        fock matrix
!> \param ma_max Size of matrix blocks
!> \param mb_max Size of matrix blocks
!> \param mc_max Size of matrix blocks
!> \param md_max Size of matrix blocks
!> \param fac multiplication factor (spin)
!> \param symm_fac multiplication factor (symmetry)
!> \param density upper triangular density matrix
!> \param ks upper triangular fock matrix
!> \param prim primitive integrals
!> \param pbd buffer that will contain P(b,d)
!> \param pbc buffer that will contain P(b,c)
!> \param pad buffer that will contain P(a,d)
!> \param pac buffer that will contain P(a,c)
!> \param kbd buffer for KS(b,d)
!> \param kbc buffer for KS(b,c)
!> \param kad buffer for KS(a,d)
!> \param kac buffer for KS(a,c)
!> \param iatom ...
!> \param jatom ...
!> \param katom ...
!> \param latom ...
!> \param iset ...
!> \param jset ...
!> \param kset ...
!> \param lset ...
!> \param offset_bd_set ...
!> \param offset_bc_set ...
!> \param offset_ad_set ...
!> \param offset_ac_set ...
!> \param atomic_offset_bd ...
!> \param atomic_offset_bc ...
!> \param atomic_offset_ad ...
!> \param atomic_offset_ac ...
!> \par History
!>      03.2009 created [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************

   SUBROUTINE update_fock_matrix(ma_max, mb_max, mc_max, md_max, &
                                 fac, symm_fac, density, ks, prim, &
                                 pbd, pbc, pad, pac, kbd, kbc, kad, kac, &
                                 iatom, jatom, katom, latom, &
                                 iset, jset, kset, lset, offset_bd_set, offset_bc_set, offset_ad_set, &
                                 offset_ac_set, atomic_offset_bd, atomic_offset_bc, atomic_offset_ad, &
                                 atomic_offset_ac)

      INTEGER, INTENT(IN)                                :: ma_max, mb_max, mc_max, md_max
      REAL(dp), INTENT(IN)                               :: fac, symm_fac
      REAL(dp), DIMENSION(:), INTENT(IN)                 :: density
      REAL(dp), DIMENSION(:), INTENT(INOUT)              :: ks
      REAL(dp), DIMENSION(ma_max*mb_max*mc_max*md_max), &
         INTENT(IN)                                      :: prim
      REAL(dp), DIMENSION(*), INTENT(INOUT)              :: pbd, pbc, pad, pac, kbd, kbc, kad, kac
      INTEGER, INTENT(IN)                                :: iatom, jatom, katom, latom, iset, jset, &
                                                            kset, lset
      INTEGER, DIMENSION(:, :), POINTER, INTENT(IN)      :: offset_bd_set, offset_bc_set, &
                                                            offset_ad_set, offset_ac_set
      INTEGER, INTENT(IN)                                :: atomic_offset_bd, atomic_offset_bc, &
                                                            atomic_offset_ad, atomic_offset_ac

      INTEGER                                            :: i, j, ma, mb, mc, md, offset_ac, &
                                                            offset_ad, offset_bc, offset_bd
      REAL(dp)                                           :: ki

      IF (jatom >= latom) THEN
         i = 1
         offset_bd = offset_bd_set(jset, lset) + atomic_offset_bd - 1
         j = offset_bd
         DO md = 1, md_max
            DO mb = 1, mb_max
               pbd(i) = density(j)
               i = i + 1
               j = j + 1
            END DO
         END DO
      ELSE
         i = 1
         offset_bd = offset_bd_set(lset, jset) + atomic_offset_bd - 1
         DO md = 1, md_max
            j = offset_bd + md - 1
            DO mb = 1, mb_max
               pbd(i) = density(j)
               i = i + 1
               j = j + md_max
            END DO
         END DO
      END IF
      IF (jatom >= katom) THEN
         i = 1
         offset_bc = offset_bc_set(jset, kset) + atomic_offset_bc - 1
         j = offset_bc
         DO mc = 1, mc_max
            DO mb = 1, mb_max
               pbc(i) = density(j)
               i = i + 1
               j = j + 1
            END DO
         END DO
      ELSE
         i = 1
         offset_bc = offset_bc_set(kset, jset) + atomic_offset_bc - 1
         DO mc = 1, mc_max
            j = offset_bc + mc - 1
            DO mb = 1, mb_max
               pbc(i) = density(j)
               i = i + 1
               j = j + mc_max
            END DO
         END DO
      END IF
      IF (iatom >= latom) THEN
         i = 1
         offset_ad = offset_ad_set(iset, lset) + atomic_offset_ad - 1
         j = offset_ad
         DO md = 1, md_max
            DO ma = 1, ma_max
               pad(i) = density(j)
               i = i + 1
               j = j + 1
            END DO
         END DO
      ELSE
         i = 1
         offset_ad = offset_ad_set(lset, iset) + atomic_offset_ad - 1
         DO md = 1, md_max
            j = offset_ad + md - 1
            DO ma = 1, ma_max
               pad(i) = density(j)
               i = i + 1
               j = j + md_max
            END DO
         END DO
      END IF
      IF (iatom >= katom) THEN
         i = 1
         offset_ac = offset_ac_set(iset, kset) + atomic_offset_ac - 1
         j = offset_ac
         DO mc = 1, mc_max
            DO ma = 1, ma_max
               pac(i) = density(j)
               i = i + 1
               j = j + 1
            END DO
         END DO
      ELSE
         i = 1
         offset_ac = offset_ac_set(kset, iset) + atomic_offset_ac - 1
         DO mc = 1, mc_max
            j = offset_ac + mc - 1
            DO ma = 1, ma_max
               pac(i) = density(j)
               i = i + 1
               j = j + mc_max
            END DO
         END DO
      END IF

      CALL contract_block(ma_max, mb_max, mc_max, md_max, kbd, kbc, kad, kac, pbd, pbc, pad, pac, prim, fac*symm_fac)
      IF (jatom >= latom) THEN
         i = 1
         j = offset_bd
         DO md = 1, md_max
            DO mb = 1, mb_max
               ki = kbd(i)
!$OMP           ATOMIC
               ks(j) = ks(j) + ki
               i = i + 1
               j = j + 1
            END DO
         END DO
      ELSE
         i = 1
         DO md = 1, md_max
            j = offset_bd + md - 1
            DO mb = 1, mb_max
               ki = kbd(i)
!$OMP           ATOMIC
               ks(j) = ks(j) + ki
               i = i + 1
               j = j + md_max
            END DO
         END DO
      END IF
      IF (jatom >= katom) THEN
         i = 1
         j = offset_bc
         DO mc = 1, mc_max
            DO mb = 1, mb_max
               ki = kbc(i)
!$OMP           ATOMIC
               ks(j) = ks(j) + ki
               i = i + 1
               j = j + 1
            END DO
         END DO
      ELSE
         i = 1
         DO mc = 1, mc_max
            j = offset_bc + mc - 1
            DO mb = 1, mb_max
               ki = kbc(i)
!$OMP           ATOMIC
               ks(j) = ks(j) + ki
               i = i + 1
               j = j + mc_max
            END DO
         END DO
      END IF
      IF (iatom >= latom) THEN
         i = 1
         j = offset_ad
         DO md = 1, md_max
            DO ma = 1, ma_max
               ki = kad(i)
!$OMP           ATOMIC
               ks(j) = ks(j) + ki
               i = i + 1
               j = j + 1
            END DO
         END DO
      ELSE
         i = 1
         DO md = 1, md_max
            j = offset_ad + md - 1
            DO ma = 1, ma_max
               ki = kad(i)
!$OMP           ATOMIC
               ks(j) = ks(j) + ki
               i = i + 1
               j = j + md_max
            END DO
         END DO
      END IF
      IF (iatom >= katom) THEN
         i = 1
         j = offset_ac
         DO mc = 1, mc_max
            DO ma = 1, ma_max
               ki = kac(i)
!$OMP           ATOMIC
               ks(j) = ks(j) + ki
               i = i + 1
               j = j + 1
            END DO
         END DO
      ELSE
         i = 1
         DO mc = 1, mc_max
            j = offset_ac + mc - 1
            DO ma = 1, ma_max
               ki = kac(i)
!$OMP           ATOMIC
               ks(j) = ks(j) + ki
               i = i + 1
               j = j + mc_max
            END DO
         END DO
      END IF
   END SUBROUTINE update_fock_matrix

! **************************************************************************************************
!> \brief ...
!> \param ma_max ...
!> \param mb_max ...
!> \param mc_max ...
!> \param md_max ...
!> \param fac ...
!> \param symm_fac ...
!> \param density ...
!> \param ks ...
!> \param prim ...
!> \param pbd ...
!> \param pbc ...
!> \param pad ...
!> \param pac ...
!> \param kbd ...
!> \param kbc ...
!> \param kad ...
!> \param kac ...
!> \param iatom ...
!> \param jatom ...
!> \param katom ...
!> \param latom ...
!> \param iset ...
!> \param jset ...
!> \param kset ...
!> \param lset ...
!> \param offset_bd_set ...
!> \param offset_bc_set ...
!> \param offset_ad_set ...
!> \param offset_ac_set ...
!> \param atomic_offset_bd ...
!> \param atomic_offset_bc ...
!> \param atomic_offset_ad ...
!> \param atomic_offset_ac ...
! **************************************************************************************************
   SUBROUTINE update_fock_matrix_as(ma_max, mb_max, mc_max, md_max, &
                                    fac, symm_fac, density, ks, prim, &
                                    pbd, pbc, pad, pac, kbd, kbc, kad, kac, &
                                    iatom, jatom, katom, latom, &
                                    iset, jset, kset, lset, offset_bd_set, offset_bc_set, offset_ad_set, &
                                    offset_ac_set, atomic_offset_bd, atomic_offset_bc, atomic_offset_ad, &
                                    atomic_offset_ac)

      INTEGER, INTENT(IN)                                :: ma_max, mb_max, mc_max, md_max
      REAL(dp), INTENT(IN)                               :: fac, symm_fac
      REAL(dp), DIMENSION(:), INTENT(IN)                 :: density
      REAL(dp), DIMENSION(:), INTENT(INOUT)              :: ks
      REAL(dp), DIMENSION(ma_max*mb_max*mc_max*md_max), &
         INTENT(IN)                                      :: prim
      REAL(dp), DIMENSION(*), INTENT(INOUT)              :: pbd, pbc, pad, pac, kbd, kbc, kad, kac
      INTEGER, INTENT(IN)                                :: iatom, jatom, katom, latom, iset, jset, &
                                                            kset, lset
      INTEGER, DIMENSION(:, :), POINTER                  :: offset_bd_set, offset_bc_set, &
                                                            offset_ad_set, offset_ac_set
      INTEGER, INTENT(IN)                                :: atomic_offset_bd, atomic_offset_bc, &
                                                            atomic_offset_ad, atomic_offset_ac

      INTEGER                                            :: i, j, ma, mb, mc, md, offset_ac, &
                                                            offset_ad, offset_bc, offset_bd

      IF (jatom >= latom) THEN
         i = 1
         offset_bd = offset_bd_set(jset, lset) + atomic_offset_bd - 1
         j = offset_bd
         DO md = 1, md_max
            DO mb = 1, mb_max
               pbd(i) = +density(j)
               i = i + 1
               j = j + 1
            END DO
         END DO
      ELSE
         i = 1
         offset_bd = offset_bd_set(lset, jset) + atomic_offset_bd - 1
         DO md = 1, md_max
            j = offset_bd + md - 1
            DO mb = 1, mb_max
               pbd(i) = -density(j)
               i = i + 1
               j = j + md_max
            END DO
         END DO
      END IF
      IF (jatom >= katom) THEN
         i = 1
         offset_bc = offset_bc_set(jset, kset) + atomic_offset_bc - 1
         j = offset_bc
         DO mc = 1, mc_max
            DO mb = 1, mb_max
               pbc(i) = -density(j)
               i = i + 1
               j = j + 1
            END DO
         END DO
      ELSE
         i = 1
         offset_bc = offset_bc_set(kset, jset) + atomic_offset_bc - 1
         DO mc = 1, mc_max
            j = offset_bc + mc - 1
            DO mb = 1, mb_max
               pbc(i) = density(j)
               i = i + 1
               j = j + mc_max
            END DO
         END DO
      END IF
      IF (iatom >= latom) THEN
         i = 1
         offset_ad = offset_ad_set(iset, lset) + atomic_offset_ad - 1
         j = offset_ad
         DO md = 1, md_max
            DO ma = 1, ma_max
               pad(i) = -density(j)
               i = i + 1
               j = j + 1
            END DO
         END DO
      ELSE
         i = 1
         offset_ad = offset_ad_set(lset, iset) + atomic_offset_ad - 1
         DO md = 1, md_max
            j = offset_ad + md - 1
            DO ma = 1, ma_max
               pad(i) = density(j)
               i = i + 1
               j = j + md_max
            END DO
         END DO
      END IF
      IF (iatom >= katom) THEN
         i = 1
         offset_ac = offset_ac_set(iset, kset) + atomic_offset_ac - 1
         j = offset_ac
         DO mc = 1, mc_max
            DO ma = 1, ma_max
               pac(i) = +density(j)
               i = i + 1
               j = j + 1
            END DO
         END DO
      ELSE
         i = 1
         offset_ac = offset_ac_set(kset, iset) + atomic_offset_ac - 1
         DO mc = 1, mc_max
            j = offset_ac + mc - 1
            DO ma = 1, ma_max
               pac(i) = -density(j)
               i = i + 1
               j = j + mc_max
            END DO
         END DO
      END IF

      CALL contract_block(ma_max, mb_max, mc_max, md_max, kbd, kbc, kad, kac, pbd, pbc, pad, pac, prim, fac*symm_fac)

      IF (jatom >= latom) THEN
         i = 1
         j = offset_bd
         DO md = 1, md_max
            DO mb = 1, mb_max
!$OMP           ATOMIC
               ks(j) = ks(j) + kbd(i)
               i = i + 1
               j = j + 1
            END DO
         END DO
      ELSE
         i = 1
         DO md = 1, md_max
            j = offset_bd + md - 1
            DO mb = 1, mb_max
!$OMP           ATOMIC
               ks(j) = ks(j) - kbd(i)
               i = i + 1
               j = j + md_max
            END DO
         END DO
      END IF
      IF (jatom >= katom) THEN
         i = 1
         j = offset_bc
         DO mc = 1, mc_max
            DO mb = 1, mb_max
!$OMP           ATOMIC
               ks(j) = ks(j) - kbc(i)
               i = i + 1
               j = j + 1
            END DO
         END DO
      ELSE
         i = 1
         DO mc = 1, mc_max
            j = offset_bc + mc - 1
            DO mb = 1, mb_max
!$OMP           ATOMIC
               ks(j) = ks(j) + kbc(i)
               i = i + 1
               j = j + mc_max
            END DO
         END DO
      END IF
      IF (iatom >= latom) THEN
         i = 1
         j = offset_ad
         DO md = 1, md_max
            DO ma = 1, ma_max
!$OMP           ATOMIC
               ks(j) = ks(j) - kad(i)
               i = i + 1
               j = j + 1
            END DO
         END DO
      ELSE
         i = 1
         DO md = 1, md_max
            j = offset_ad + md - 1
            DO ma = 1, ma_max
!$OMP           ATOMIC
               ks(j) = ks(j) + kad(i)
               i = i + 1
               j = j + md_max
            END DO
         END DO
      END IF
! XXXXXXXXXXXXXXXXXXXXXXXX
      IF (iatom >= katom) THEN
         i = 1
         j = offset_ac
         DO mc = 1, mc_max
            DO ma = 1, ma_max
!$OMP           ATOMIC
               ks(j) = ks(j) + kac(i)
               i = i + 1
               j = j + 1
            END DO
         END DO
      ELSE
         i = 1
         DO mc = 1, mc_max
            j = offset_ac + mc - 1
            DO ma = 1, ma_max
!$OMP           ATOMIC
               ks(j) = ks(j) - kac(i)
               i = i + 1
               j = j + mc_max
            END DO
         END DO
      END IF

   END SUBROUTINE update_fock_matrix_as

! **************************************************************************************************
!> \brief ...
!> \param i ...
!> \param j ...
!> \param k ...
!> \param l ...
!> \param set_offsets ...
!> \param atom_offsets ...
!> \param iset ...
!> \param jset ...
!> \param kset ...
!> \param lset ...
!> \param ma_max ...
!> \param mb_max ...
!> \param mc_max ...
!> \param md_max ...
!> \param prim ...
!> \param output_unit ...
! **************************************************************************************************
   SUBROUTINE print_integrals(i, j, k, l, set_offsets, atom_offsets, iset, jset, kset, lset, &
                              ma_max, mb_max, mc_max, md_max, prim, output_unit)
      INTEGER                                            :: i, j, k, l
      INTEGER, DIMENSION(:, :, :, :), POINTER            :: set_offsets
      INTEGER, DIMENSION(:, :), POINTER                  :: atom_offsets
      INTEGER                                            :: iset, jset, kset, lset, ma_max, mb_max, &
                                                            mc_max, md_max
      REAL(dp), DIMENSION(ma_max*mb_max*mc_max*md_max), &
         INTENT(IN)                                      :: prim
      INTEGER, OPTIONAL                                  :: output_unit

      REAL(KIND=dp), PARAMETER                           :: eps_int = 1.0E-13_dp

      INTEGER                                            :: iint, ma, mb, mc, md, my_output_unit

      my_output_unit = 99
      IF (PRESENT(output_unit)) my_output_unit = output_unit

      iint = 0
      DO md = 1, md_max
         DO mc = 1, mc_max
            DO mb = 1, mb_max
               DO ma = 1, ma_max
                  iint = iint + 1
                  IF (ABS(prim(iint)) > eps_int) THEN
                     IF (my_output_unit > 0) THEN
                        WRITE (my_output_unit, *) atom_offsets(i, 1) + ma + set_offsets(iset, 1, i, 1) - 1, &
                           atom_offsets(j, 1) + ma + set_offsets(jset, 1, j, 1) - 1, &
                           atom_offsets(k, 1) + ma + set_offsets(kset, 1, k, 1) - 1, &
                           atom_offsets(l, 1) + ma + set_offsets(lset, 1, l, 1) - 1, &
                           prim(iint)
                     END IF
                  END IF
               END DO
            END DO
         END DO
      END DO

   END SUBROUTINE print_integrals

! **************************************************************************************************
!> \brief computes four center integrals for a full basis set and updates the
!>        Kohn-Sham matrix and energy. Uses all 8 eri symmetries. Based on original
!>        implementation by Manuel Guidon
!> \param qs_env ...
!> \param x_data - data related HFX
!> \param ks_matrix - kohn-sham matrix in ao basis
!> \param ehfx - energy calculated with the updated HFX matrix
!> \param rho_ao - density matrix in ao basis
!> \param hfx_section - input_section HFX
!> \param para_env - MPI environment
!> \param geometry_did_change flag that indicates we have to recalc integrals
!> \param irep Index for the HFX replica
!> \param distribute_fock_matrix Flag that indicates whether to communicate the
!>        new fock matrix or not
!> \param ispin ...
!> \param nspins ...
!> \par History
!>      09.2026 created [Johannes Menzel]
!> \author Johannes Menzel
! **************************************************************************************************
   SUBROUTINE hfx_libheric_integrate_four_center(qs_env, x_data, ks_matrix, ehfx, rho_ao, &
                                                 hfx_section, para_env, geometry_did_change, irep, &
                                                 distribute_fock_matrix, ispin, nspins)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_type), POINTER, INTENT(IN)                :: x_data
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: ks_matrix
      REAL(KIND=dp), INTENT(OUT)                         :: ehfx
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao
      TYPE(section_vals_type), POINTER                   :: hfx_section
      TYPE(mp_para_env_type), POINTER                    :: para_env
      LOGICAL                                            :: geometry_did_change
      INTEGER                                            :: irep
      LOGICAL, INTENT(IN)                                :: distribute_fock_matrix
      INTEGER, INTENT(IN)                                :: ispin
      INTEGER, INTENT(IN), OPTIONAL                      :: nspins

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_libheric_integrate_four_center'

      INTEGER                                            :: handle, i, i_thread, ikind, iw, l_max, &
                                                            max_npgf, max_nsgf_total, &
                                                            max_nsgf_total_l, max_set, &
                                                            max_set_global, max_shl, natom, nkind
      INTEGER                                            :: handle_getP, iatom, jatom, my_nspins, &
                                                            n_classes_on_rank, n_quartet_classes, &
                                                            quartet_class_idx
      INTEGER(int_8)                                     :: atom_ij_idx, curr_memory
      INTEGER(int_8), ALLOCATABLE, DIMENSION(:)          :: n_quartets
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: kind_of, max_set_l, next_quartet_buf, &
                                                            next_quartet_idx
      LOGICAL                                            :: do_periodic, do_p_screening
      LOGICAL                                            :: is_anti_symmetric, my_geo_change
      REAL(dp)                                           :: eps_schwarz, fac, log10_eps_schwarz, &
                                                            t_start, t_stop
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: timings
      REAL(dp), DIMENSION(:, :), POINTER                 :: full_density_alpha, full_density_beta
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(hfx_basis_type), DIMENSION(:), POINTER        :: basis_parameter
      TYPE(hfx_libheric_acc_device), ALLOCATABLE, &
         DIMENSION(:)                                    :: acc_devices
      TYPE(hfx_libheric_acc_kind), ALLOCATABLE, &
         DIMENSION(:)                                    :: acc_kinds
      TYPE(hfx_libheric_accelerator_context), &
         ALLOCATABLE, DIMENSION(:)                       :: ctx_handles
      TYPE(hfx_libheric_atom_pair_list_type), &
         ALLOCATABLE, DIMENSION(:, :)                    :: atom_pairs
      TYPE(hfx_libheric_basis_type), DIMENSION(:, :), &
         ALLOCATABLE                                     :: basis_parameter_l
      TYPE(hfx_libheric_cell_type), DIMENSION(:), &
         ALLOCATABLE                                     :: sorted_cells
      TYPE(mp_win_type)                                  :: next_quartet_idx_win
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)

      ehfx = 0.0_dp

      ! This is not very clean, but effective. ispin can only be 2 if we do the beta spin part in core
      my_geo_change = geometry_did_change
      IF (ispin == 2) my_geo_change = .FALSE.

      my_nspins = 0
      IF (PRESENT(nspins)) my_nspins = nspins

      logger => cp_get_default_logger()

      ! Number of image matrices in k-point calculations (nkimages == 1 -> no kpoints)
      CPASSERT(SIZE(rho_ao, 2) == 1)
      is_anti_symmetric = dbcsr_get_matrix_type(rho_ao(1, 1)%matrix) == dbcsr_type_antisymmetric

      IF (my_geo_change) THEN
         CALL m_memory(curr_memory)
         CALL para_env%max(curr_memory)
         iw = cp_print_key_unit_nr(logger, hfx_section, "HF_INFO", &
                                   extension=".scfLog")
         IF (iw > 0) THEN
            WRITE (UNIT=iw, FMT="(/,(T3,A,T60,I21))") &
               "HFX_MEM_INFO| Est. max. program size before HFX [MiB]:", curr_memory/(1024*1024)
            CALL m_flush(iw)
         END IF
         CALL cp_print_key_finished_output(iw, logger, hfx_section, &
                                           "HF_INFO")
      END IF

      basis_parameter => x_data%basis_parameter
      l_max = MAXVAL([(MAXVAL(basis_parameter(ikind)%lmax), ikind=1, SIZE(basis_parameter))])
      CALL r12_fundamentals_init(4*l_max, x_data%potential_parameter, para_env)

      ! TODO move to a one-time init: this is process-global, and release() has no owner yet
      IF (.NOT. hfx_libheric_initialize(para_env%mepos)) CPABORT("Failed to initialize libheric")

      CALL get_qs_env(qs_env=qs_env, cell=cell, dft_control=dft_control)
      IF (my_nspins == 0) my_nspins = dft_control%nspins
      do_periodic = x_data%periodic_parameter%do_periodic
      IF (do_periodic) THEN
         !! Rebuild neighbor lists in case the cell has changed (i.e. NPT MD)
         x_data%periodic_parameter%number_of_shells = x_data%periodic_parameter%mode
         CALL hfx_create_neighbor_cells(x_data, x_data%periodic_parameter%number_of_shells_from_input, &
                                        cell, i_thread=1)
      END IF
      CALL hfx_libheric_sorted_cells_from_hfx_cells(sorted_cells, x_data%neighbor_cells, cell)

      CALL hfx_libheric_create_basis_types(basis_parameter, basis_parameter_l, l_max, &
                                           dft_control%qs_control%eps_pgf_orb)

      ! DELETE-BEFORE-PULL-REQUEST (basis-verify): test-only lossless-repacking check; the subroutine it
      ! calls carries the same marker and must go with it.
      CALL hfx_libheric_verify_basis_tables(basis_parameter, basis_parameter_l, l_max, irep, ispin)

      CALL get_qs_env(qs_env=qs_env, particle_set=particle_set, atomic_kind_set=atomic_kind_set)
      CALL get_atomic_kind_set(atomic_kind_set=atomic_kind_set, kind_of=kind_of)
      natom = SIZE(particle_set, 1)
      nkind = SIZE(basis_parameter)

      calc_size_bounds: BLOCK
         INTEGER                        :: l, ikind
         max_nsgf_total = 0
         max_nsgf_total_l = 0
         max_npgf = 0
         ALLOCATE (max_set_l(0:l_max))
         max_set = 0
         max_shl = 0
         DO l = 0, l_max
            max_set_l(l) = 0
            DO ikind = 1, nkind
               max_nsgf_total_l = MAX(max_nsgf_total_l, basis_parameter_l(ikind, l)%nsgf_total)
               max_nsgf_total = MAX(max_nsgf_total, basis_parameter(ikind)%nsgf_total)
               max_npgf = MAX(max_npgf, MAXVAL(basis_parameter_l(ikind, l)%npgf))
               max_set_l(l) = MAX(max_set_l(l), basis_parameter_l(ikind, l)%nset)
               max_shl = MAX(max_shl, MAXVAL(basis_parameter_l(ikind, l)%nshell))
            END DO
            max_set = MAX(max_set, max_set_l(l))
         END DO
      END BLOCK calc_size_bounds
      max_set_global = x_data%basis_info%max_set

      !! Get screening parameter
      eps_schwarz = x_data%screening_parameter%eps_schwarz
      IF (eps_schwarz <= 0.0_dp) THEN
         log10_eps_schwarz = log_zero
      ELSE
         log10_eps_schwarz = LOG10(eps_schwarz)
      END IF

      do_p_screening = x_data%screening_parameter%do_initial_p_screening
      ! Special treatment for MP2 with initial density screening
      IF (do_p_screening) THEN
         IF (ASSOCIATED(qs_env%mp2_env)) THEN
            IF ((qs_env%mp2_env%ri_grad%free_hfx_buffer)) THEN
               do_p_screening = ((qs_env%mp2_env%p_screen) .AND. (qs_env%mp2_env%not_last_hfx))
            ELSE
               do_p_screening = .FALSE.
            END IF
         END IF
      END IF

      BLOCK
         INTEGER :: nthreads
         nthreads = 1
         i_thread = 0
         IF (.NOT. x_data%screen_funct_is_initialized) THEN
         !! Initialize pgf product radius estimate functions for crude far field screening
            CALL calc_pair_dist_radii(qs_env, basis_parameter, x_data%pair_dist_radii_pgf, &
                                      max_set_global, max_npgf, eps_schwarz, nthreads, i_thread)
         !! Initialize screening functions for near field estimates
            CALL calc_screening_functions(qs_env, basis_parameter, x_data%eri4_context, x_data%potential_parameter, &
                                          x_data%screen_funct_coeffs_set, &
                                          x_data%screen_funct_coeffs_kind, &
                                          x_data%screen_funct_coeffs_pgf, &
                                          x_data%pair_dist_radii_pgf, &
                                          max_set_global, max_npgf, nthreads, i_thread)
            x_data%screen_funct_is_initialized = .TRUE.
         END IF
      END BLOCK

      CALL hfx_libheric_build_atom_pair_lists(natom, nkind, l_max, atom_pairs, kind_of, particle_set, &
                                              basis_parameter_l, do_periodic, &
                                              x_data%screen_funct_coeffs_kind, &
                                              x_data%screen_funct_coeffs_set, log10_eps_schwarz, cell)

      ! DELETE-BEFORE-PULL-REQUEST (pairlist-verify): test-only comparison of the lists just built against
      ! build_pair_list; the checker carries the same marker and must be deleted with it. The lists are
      ! freed right away here because nothing consumes them until the submission loops land.
      CALL hfx_libheric_verify_pair_lists(basis_parameter, basis_parameter_l, l_max, kind_of, &
                                          particle_set, do_periodic, x_data%screen_funct_coeffs_set, &
                                          x_data%screen_funct_coeffs_kind, log10_eps_schwarz, cell, &
                                          max_set_global, atom_pairs, irep, ispin)

      !! Calculate helper array that stores if a certain atomic pair is associated in the KS matrix
      IF (my_geo_change) THEN
         CALL get_atomic_block_maps(ks_matrix(1, 1)%matrix, basis_parameter, kind_of, &
                                    x_data%is_assoc_atomic_block, x_data%number_of_p_entries, &
                                    para_env, x_data%atomic_block_offset, x_data%set_offset, &
                                    x_data%block_offset, x_data%map_atoms_to_cpus, nkind)

         !! Get occupation of KS-matrix
         outer: DO iatom = 1, natom
            DO jatom = iatom, natom
               IF (x_data%is_assoc_atomic_block(jatom, iatom) == 0) THEN
                  CALL cp_warn(__LOCATION__, &
                               "The Kohn Sham matrix is not 100% occupied. This "// &
                               "may result in incorrect Hartree-Fock results. Setting "// &
                               "MIN_PAIR_LIST_RADIUS to -1 in the QS section ensures a "// &
                               "fully occupied KS matrix. For more information "// &
                               "see FAQ: https://www.cp2k.org/faq:hfx_eps_warning")
                  EXIT outer
               END IF
            END DO
         END DO outer
      END IF

      !! Get the full density from all the processors
      NULLIFY (full_density_alpha, full_density_beta)
      ALLOCATE (full_density_alpha(x_data%block_offset(para_env%num_pe + 1), 1))
      IF (.NOT. x_data%general_parameter%treat_lsd_in_core .OR. my_nspins == 1) THEN
         CALL timeset(routineN//"_getP", handle_getP)
         CALL get_full_density(para_env, full_density_alpha(:, 1), rho_ao(ispin, 1)%matrix, &
                               x_data%number_of_p_entries, x_data%block_offset, &
                               kind_of, basis_parameter, get_max_vals_spin=.FALSE., &
                               antisymmetric=is_anti_symmetric)

         IF (my_nspins == 2) THEN
            ALLOCATE (full_density_beta(x_data%block_offset(para_env%num_pe + 1), 1))
            CALL get_full_density(para_env, full_density_beta(:, 1), rho_ao(2, 1)%matrix, &
                                  x_data%number_of_p_entries, x_data%block_offset, &
                                  kind_of, basis_parameter, get_max_vals_spin=.FALSE., &
                                  antisymmetric=is_anti_symmetric)
         END IF
         CALL timestop(handle_getP)

         !! Calculate the max values of the density matrix actual_pmax stores the data from the actual density matrix
         !! and x_data%initial_p stores the same for the initial guess. The initial guess is updated only in the case of
         !! a changed geometry
         IF (do_p_screening) THEN
            IF (my_geo_change) THEN
               CALL update_pmax_mat(x_data%initial_p, x_data%map_atom_to_kind_atom, &
                                    x_data%set_offset, x_data%atomic_block_offset, &
                                    x_data%pmax_atom, full_density_alpha, full_density_beta, &
                                    natom, kind_of, basis_parameter, nkind, &
                                    x_data%is_assoc_atomic_block, my_nspins)
            END IF
         END IF
      ELSE
         IF (do_p_screening) THEN
            CALL timeset(routineN//"_getP", handle_getP)
            CALL get_full_density(para_env, full_density_alpha(:, 1), rho_ao(1, 1)%matrix, &
                                  x_data%number_of_p_entries, x_data%block_offset, &
                                  kind_of, basis_parameter, get_max_vals_spin=.TRUE., &
                                  rho_beta=rho_ao(2, 1)%matrix, antisymmetric=is_anti_symmetric)
            CALL timestop(handle_getP)

            !! Calculate the max values of the density matrix actual_pmax stores the data from the actual density matrix
            !! and x_data%initial_p stores the same for the initial guess. The initial guess is updated only in the case of
            !! a changed geometry
            IF (my_geo_change) THEN
               CALL update_pmax_mat(x_data%initial_p, x_data%map_atom_to_kind_atom, &
                                    x_data%set_offset, x_data%atomic_block_offset, &
                                    x_data%pmax_atom, full_density_alpha, full_density_beta, &
                                    natom, kind_of, basis_parameter, nkind, &
                                    x_data%is_assoc_atomic_block, my_nspins)
            END IF
         END IF
         ! ** Now get the density(ispin)
         CALL get_full_density(para_env, full_density_alpha(:, 1), rho_ao(ispin, 1)%matrix, &
                               x_data%number_of_p_entries, x_data%block_offset, &
                               kind_of, basis_parameter, get_max_vals_spin=.FALSE., &
                               antisymmetric=is_anti_symmetric)
      END IF

      ALLOCATE (x_data%full_ks_alpha(x_data%block_offset(para_env%num_pe + 1), 1))
      x_data%full_ks_alpha = 0.0_dp

      IF (.NOT. x_data%general_parameter%treat_lsd_in_core) THEN
         IF (my_nspins == 2) THEN
            ALLOCATE (x_data%full_ks_beta(x_data%block_offset(para_env%num_pe + 1), 1))
            x_data%full_ks_beta = 0.0_dp
         END IF
      END IF

      !! Initialize a prefactor depending on the fraction and the number of spins
      IF (my_nspins == 1) THEN
         fac = 0.5_dp*x_data%general_parameter%fraction
      ELSE
         fac = 1.0_dp*x_data%general_parameter%fraction
      END IF

      !! Clean up: nothing consumes the densities or the K buffer until the integrals libheric returns
      !! are contracted with them, so they are released here, as hfx_libheric_free_atom_pair_lists does
      !! for the pair lists.
      DEALLOCATE (full_density_alpha, x_data%full_ks_alpha)
      IF (.NOT. x_data%general_parameter%treat_lsd_in_core .AND. my_nspins == 2) THEN
         DEALLOCATE (full_density_beta, x_data%full_ks_beta)
      END IF

      ! Search for CPU accelerator is implicit
      ALLOCATE (acc_kinds(0))
      CALL hfx_libheric_query_accelerator_devices(acc_kinds, acc_devices)
      iw = cp_print_key_unit_nr(logger, hfx_section, "HF_INFO", extension=".scfLog")
      IF (iw > 0) THEN
         WRITE (iw, "(T3,A,I2,A)") "HFX_LIBHERIC_INFO| Discovered ", SIZE(acc_devices), " acc_devices"
         DO i = 1, SIZE(acc_devices)
            WRITE (iw, "(T3,12A,I3,2A)") "HFX_LIBHERIC_INFO|", &
               " -> DEVICE @ ", TRIM(acc_devices(i)%bdf), &
               " of kind (", TRIM(acc_devices(i)%kind%name), &
               ", ", TRIM(acc_devices(i)%kind%type), &
               ", ", TRIM(acc_devices(i)%kind%library), &
               ") -- ", TRIM(acc_devices(i)%name), &
               " on ", acc_devices(i)%num_cores, &
               "x ", TRIM(acc_devices(i)%cpu_name)
         END DO
         CALL m_flush(iw)
      END IF
      CALL cp_print_key_finished_output(iw, logger, hfx_section, "HF_INFO")

      CALL hfx_libheric_create_accelerator_contexts(max_set, nkind, l_max, basis_parameter_l, &
                                                    cell%hmat, acc_devices(1), particle_set, &
                                                    INT(128*(1024**2), int_8), .FALSE., ctx_handles)

      !! First num_pe quartet_classes are assigned round-robin to ranks
      !! The remaining quartet classes are obtained first-come-first-serve using the MPI-window
      ALLOCATE (next_quartet_idx(1), source=(para_env%num_pe + 1))
      ALLOCATE (next_quartet_buf(1))
      CALL next_quartet_idx_win%create(next_quartet_buf(:), para_env%mp_comm_type)
      IF (para_env%is_source()) THEN
         CALL next_quartet_idx_win%lock_exc(para_env%source)
         CALL next_quartet_idx_win%put(next_quartet_idx, para_env%source, len=1)
         CALL next_quartet_idx_win%flush(para_env%source)
         CALL next_quartet_idx_win%unlock(para_env%source)
      END IF
      CALL para_env%sync()

      n_quartet_classes = (l_max + 1)**4
      n_classes_on_rank = 0
      quartet_class_idx = para_env%mepos + 1
      ALLOCATE (n_quartets(n_quartet_classes), source=0_int_8)
      ALLOCATE (timings(n_quartet_classes), source=0.0_dp)

      ! DELETE-BEFORE-PULL-REQUEST: quartet recorder, the libheric side of the comparison against
      ! qdump-libint-pNNN.txt. Opened outside the parallel region, frozen after the first call.
      CALL hfx_qdump_open("qdump-libheric", para_env%mepos)

      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(atom_ij_idx, atom_pairs, sorted_cells, cell, basis_parameter_l, n_quartet_classes, l_max, &
      !$OMP        log10_eps_schwarz, max_npgf, nkind, para_env, ctx_handles, x_data, t_start, t_stop, timings, &
      !$OMP        n_quartets, next_quartet_idx_win, next_quartet_idx, quartet_class_idx, n_classes_on_rank, &
      !$OMP        hfx_section, logger) &
      !$OMP PRIVATE(i_thread)
      i_thread = omp_get_thread_num() ! Before the BLOCK statement to circumvent bug in GCC 13.2:
      ! https://gcc.gnu.org/bugzilla/show_bug.cgi?id=114373
      parallel_compute: BLOCK
         INTEGER                                :: iatom, jatom, katom, latom, &
                                                   ikind, jkind, kkind, lkind, iw, kind_kind_idx, &
                                                   la, lb, lc, ld, swap_id
         INTEGER                                :: quartet_class(4)
         INTEGER(int_8)                         :: local_atom_ij_idx, atom_kl_idx, n_quartets_local
         LOGICAL                                :: do_p_screening
         REAL(dp)                               :: pmax_atom, screen_kind_ij, screen_kind_kl, rab2, &
                                                   rcd2
         REAL(dp), DIMENSION(:, :), POINTER     :: ptr_p_1, ptr_p_2, ptr_p_3, ptr_p_4
         TYPE(hfx_libheric_accelerator_context) :: local_ctx
         TYPE(hfx_libheric_atom_pair_type)      :: atom_pair_ij, atom_pair_kl
         TYPE(hfx_libheric_atom_quartet)        :: atom_quartet
         TYPE(hfx_libheric_pgf_pair_list_type)  :: P_list, Q_list

         local_ctx = ctx_handles(i_thread + 1)
         do_p_screening = x_data%screening_parameter%do_initial_p_screening

         ALLOCATE (P_list%pair_list(max_npgf**2))
         ALLOCATE (Q_list%pair_list(max_npgf**2))

         CALL hfx_libheric_set_potential_operator(local_ctx, x_data%potential_parameter%potential_type, &
                                                  x_data%potential_parameter%omega, &
                                                  x_data%potential_parameter%cutoff_radius, &
                                                  x_data%potential_parameter%scale_coulomb, &
                                                  x_data%potential_parameter%scale_longrange, &
                                                  x_data%potential_parameter%scale_gaussian)

         DO WHILE (quartet_class_idx <= n_quartet_classes)
            !$OMP MASTER
            t_start = m_walltime()
            n_classes_on_rank = n_classes_on_rank + 1
            !$OMP END MASTER
            n_quartets_local = 0
            quartet_class = hfx_libheric_idx_to_quartet_class(quartet_class_idx, l_max)
            la = quartet_class(1)
            lb = quartet_class(2)
            lc = quartet_class(3)
            ld = quartet_class(4)
            !$OMP MASTER
            iw = cp_print_key_unit_nr(logger, hfx_section, "HF_INFO", extension=".scfLog")
            IF (iw > 0) THEN
               WRITE (iw, "(T3,A,I3,2(A,I1,I1),A)") "HFX_LIBHERIC_INFO| Rank", para_env%mepos, &
                  " -- computing (", la, lb, "|", lc, ld, ")"
               CALL m_flush(iw)
            END IF
            CALL cp_print_key_finished_output(iw, logger, hfx_section, "HF_INFO")
            !$OMP END MASTER
            CALL hfx_libheric_set_quartet_class(local_ctx, la, lb, lc, ld)
            IF (.NOT. hfx_libheric_is_functional(local_ctx)) CPABORT("ACC not functional")
            !$OMP MASTER
            atom_ij_idx = 1
            !$OMP END MASTER
            !$OMP BARRIER
            atom_pair_loop: DO WHILE (.TRUE.)
               !$OMP CRITICAL
               local_atom_ij_idx = atom_ij_idx
               atom_ij_idx = atom_ij_idx + 1
               !$OMP END CRITICAL
               IF (local_atom_ij_idx > atom_pairs(lb, la)%atom_list_size) EXIT atom_pair_loop
               atom_pair_ij = atom_pairs(lb, la)%atom_list(local_atom_ij_idx)
               iatom = atom_pair_ij%atom1%atom_idx
               ikind = atom_pair_ij%atom1%kind_idx
               jatom = atom_pair_ij%atom2%atom_idx
               jkind = atom_pair_ij%atom2%kind_idx
               rab2 = atom_pair_ij%dist2
               DO atom_kl_idx = 1, atom_pairs(ld, lc)%atom_list_size
                  atom_pair_kl = atom_pairs(ld, lc)%atom_list(atom_kl_idx)
                  katom = atom_pair_kl%atom1%atom_idx
                  kkind = atom_pair_kl%atom1%kind_idx
                  latom = atom_pair_kl%atom2%atom_idx
                  lkind = atom_pair_kl%atom2%kind_idx
                  rcd2 = atom_pair_kl%dist2
                  IF (.NOT. (katom + latom <= iatom + jatom)) CYCLE
                  IF (((iatom + jatom) == (katom + latom)) .AND. (katom < iatom)) CYCLE

                  IF (do_p_screening) THEN
                     pmax_atom = MAX(x_data%pmax_atom(katom, iatom), &
                                     x_data%pmax_atom(latom, jatom), &
                                     x_data%pmax_atom(latom, iatom), &
                                     x_data%pmax_atom(katom, jatom))
                  ELSE
                     pmax_atom = 0.0_dp
                  END IF

                  screen_kind_ij = x_data%screen_funct_coeffs_kind(jkind, ikind)%x(1)*rab2 + &
                                   x_data%screen_funct_coeffs_kind(jkind, ikind)%x(2)
                  screen_kind_kl = x_data%screen_funct_coeffs_kind(lkind, kkind)%x(1)*rcd2 + &
                                   x_data%screen_funct_coeffs_kind(lkind, kkind)%x(2)
                  IF (screen_kind_ij + screen_kind_kl + pmax_atom < log10_eps_schwarz) CYCLE

                  !! we want to be consistent with the KS matrix. If none of the atomic indices
                  !! is associated cycle
                  IF (.NOT. (x_data%is_assoc_atomic_block(latom, iatom) >= 1 .AND. &
                             x_data%is_assoc_atomic_block(katom, iatom) >= 1 .AND. &
                             x_data%is_assoc_atomic_block(katom, jatom) >= 1 .AND. &
                             x_data%is_assoc_atomic_block(latom, jatom) >= 1)) CYCLE

                  IF (do_p_screening) THEN
                     swap_id = 0
                     kind_kind_idx = INT(get_1D_idx(kkind, ikind, INT(nkind, int_8)))
                     IF (ikind >= kkind) THEN
                        ptr_p_1 => x_data%initial_p(kind_kind_idx)%p_kind(:, :, &
                                                                          x_data%map_atom_to_kind_atom(katom), &
                                                                          x_data%map_atom_to_kind_atom(iatom))
                     ELSE
                        ptr_p_1 => x_data%initial_p(kind_kind_idx)%p_kind(:, :, &
                                                                          x_data%map_atom_to_kind_atom(iatom), &
                                                                          x_data%map_atom_to_kind_atom(katom))
                        swap_id = swap_id + 1
                     END IF
                     kind_kind_idx = INT(get_1D_idx(lkind, jkind, INT(nkind, int_8)))
                     IF (jkind >= lkind) THEN
                        ptr_p_2 => x_data%initial_p(kind_kind_idx)%p_kind(:, :, &
                                                                          x_data%map_atom_to_kind_atom(latom), &
                                                                          x_data%map_atom_to_kind_atom(jatom))
                     ELSE
                        ptr_p_2 => x_data%initial_p(kind_kind_idx)%p_kind(:, :, &
                                                                          x_data%map_atom_to_kind_atom(jatom), &
                                                                          x_data%map_atom_to_kind_atom(latom))
                        swap_id = swap_id + 2
                     END IF
                     kind_kind_idx = INT(get_1D_idx(lkind, ikind, INT(nkind, int_8)))
                     IF (ikind >= lkind) THEN
                        ptr_p_3 => x_data%initial_p(kind_kind_idx)%p_kind(:, :, &
                                                                          x_data%map_atom_to_kind_atom(latom), &
                                                                          x_data%map_atom_to_kind_atom(iatom))
                     ELSE
                        ptr_p_3 => x_data%initial_p(kind_kind_idx)%p_kind(:, :, &
                                                                          x_data%map_atom_to_kind_atom(iatom), &
                                                                          x_data%map_atom_to_kind_atom(latom))
                        swap_id = swap_id + 4
                     END IF
                     kind_kind_idx = INT(get_1D_idx(kkind, jkind, INT(nkind, int_8)))
                     IF (jkind >= kkind) THEN
                        ptr_p_4 => x_data%initial_p(kind_kind_idx)%p_kind(:, :, &
                                                                          x_data%map_atom_to_kind_atom(katom), &
                                                                          x_data%map_atom_to_kind_atom(jatom))
                     ELSE
                        ptr_p_4 => x_data%initial_p(kind_kind_idx)%p_kind(:, :, &
                                                                          x_data%map_atom_to_kind_atom(jatom), &
                                                                          x_data%map_atom_to_kind_atom(katom))
                        swap_id = swap_id + 8
                     END IF
                  END IF

                  ASSOCIATE (bas_lai => basis_parameter_l(ikind, la), &
                             bas_lbj => basis_parameter_l(jkind, lb), &
                             bas_lck => basis_parameter_l(kkind, lc), &
                             bas_ldl => basis_parameter_l(lkind, ld))
                     IF (.NOT. hfx_libheric_prefetch_cached_atom_quartet( &
                        local_ctx, iatom - 1, jatom - 1, katom - 1, latom - 1)) THEN
                        CALL hfx_libheric_set_atom_ids(local_ctx, iatom - 1, jatom - 1, katom - 1, latom - 1)
                        CALL hfx_libheric_submit_shellset_quartets(local_ctx, x_data, atom_pairs(lb, la), atom_pairs(ld, lc), &
                                                                   atom_pair_ij, atom_pair_kl, bas_lai, bas_lbj, bas_lck, &
                                                                   bas_ldl, ptr_p_1, ptr_p_2, ptr_p_3, ptr_p_4, swap_id, &
                                                                   screen_kind_kl, pmax_atom, log10_eps_schwarz, &
                                                                   do_p_screening, sorted_cells, cell, P_list, Q_list, &
                                                                   n_quartets_local)
                     END IF
                  END ASSOCIATE
                  DO WHILE (hfx_libheric_get_next_staged_atom_quartet(local_ctx, atom_quartet))
                  END DO
               END DO

            END DO atom_pair_loop
            !$OMP BARRIER
            CALL hfx_libheric_finish_quartet_class(local_ctx)
            DO WHILE (hfx_libheric_get_next_staged_atom_quartet(local_ctx, atom_quartet))
            END DO
            !$OMP ATOMIC
            n_quartets(quartet_class_idx) = n_quartets(quartet_class_idx) + n_quartets_local
            !$OMP BARRIER
            !$OMP MASTER
            t_stop = m_walltime()
            timings(quartet_class_idx) = t_stop - t_start
            iw = cp_print_key_unit_nr(logger, hfx_section, "HF_INFO", extension=".scfLog")
            IF (iw > 0) THEN
               WRITE (UNIT=iw, FMT="(T3,A,I3,2(A,I1,I1),A,T60,A,I15,T85,A,F8.3)") &
                  "HFX_LIBHERIC_INFO| Rank", para_env%mepos, " computed (", la, lb, "|", lc, ld, ")", &
                  "quartets:", n_quartets(quartet_class_idx), "time [s]:", timings(quartet_class_idx)
               CALL m_flush(iw)
            END IF
            CALL cp_print_key_finished_output(iw, logger, hfx_section, "HF_INFO")
            CALL next_quartet_idx_win%lock_exc(para_env%source)
            CALL next_quartet_idx_win%get(next_quartet_idx, para_env%source, len=1)
            CALL next_quartet_idx_win%flush(para_env%source)
            quartet_class_idx = next_quartet_idx(1)
            next_quartet_idx(1) = next_quartet_idx(1) + 1
            CALL next_quartet_idx_win%put(next_quartet_idx, para_env%source, len=1)
            CALL next_quartet_idx_win%flush(para_env%source)
            CALL next_quartet_idx_win%unlock(para_env%source)
            !$OMP END MASTER
            !$OMP BARRIER
         END DO

         DEALLOCATE (P_list%pair_list, Q_list%pair_list)
      END BLOCK parallel_compute
      !$OMP END PARALLEL

      ! DELETE-BEFORE-PULL-REQUEST: freeze the quartet recorder, so that the dump holds the first call
      ! of this backend and nothing else, which is also what the freeze on the libint side is for.
      CALL hfx_qdump_finalize()

      iw = cp_print_key_unit_nr(logger, hfx_section, "HF_INFO", extension=".scfLog")
      IF (iw > 0) THEN
         WRITE (UNIT=iw, FMT="((T3,A,T60,I21),/)") &
            "HFX_LIBHERIC_INFO| Quartet classes computed on this rank:", n_classes_on_rank
         CALL m_flush(iw)
      END IF
      CALL cp_print_key_finished_output(iw, logger, hfx_section, "HF_INFO")

      CALL hfx_libheric_free_accelerator_contexts(ctx_handles, SIZE(ctx_handles))
      CALL next_quartet_idx_win%free()

      DEALLOCATE (acc_devices, acc_kinds, ctx_handles)
      DEALLOCATE (n_quartets, timings)
      DEALLOCATE (next_quartet_buf, next_quartet_idx)

      CALL hfx_libheric_free_atom_pair_lists(l_max, atom_pairs)

      CALL m_memory(curr_memory)

      IF (my_geo_change) THEN
         CALL para_env%max(curr_memory)
         iw = cp_print_key_unit_nr(logger, hfx_section, "HF_INFO", &
                                   extension=".scfLog")
         IF (iw > 0) THEN
            WRITE (UNIT=iw, FMT="((T3,A,T60,I21),/)") &
               "HFX_MEM_INFO| Est. max. program size after HFX  [MiB]:", curr_memory/(1024*1024)
            CALL m_flush(iw)
         END IF
         CALL cp_print_key_finished_output(iw, logger, hfx_section, &
                                           "HF_INFO")
      END IF

      CALL hfx_libheric_free_basis_types(basis_parameter_l)

      CALL timestop(handle)

      MARK_USED(distribute_fock_matrix)

   END SUBROUTINE hfx_libheric_integrate_four_center

! **************************************************************************************************
!> \brief iterate through all shellset quartets for given atom quartet and submit all non-screened
!>        quartets to libheric
!> \param ctx - libheric accelerator context
!> \param x_data - data related HFX
!> \param atom_pairs_bra/ket - holds the set-pair list for atom_pair_ij/kl
!> \param atom_pair_ij/kl - info about atoms (iatom,jatom|katom,latom)
!> \param bas_lai/lbj/lck/ldl - basis sets of (iatom,la), (jatom,lb), (katom,lc) and (latom,ld)
!> \param ptr_p_1..4 - Pointers to atomic density matrices
!> \param swap_id - Defines how the matrices are accessed
!> \param pmax_atom - log10 bound of largest pmax_atom value for atom pairs ac/ad/bc/bd
!> \param log10_eps_schwarz - screening threshold
!> \param do_p_screening - ...
!> \param sorted_cells - hfx_libheric_cells sorted by distance to origin
!> \param cell - needed for pbc calculation
!> \param P/Q_list - pgf_pair_lists, have to be allocated beforehand
!> \param n_quartets - submitted quartet counter
!> \par History
!>      09.2026 created [Johannes Menzel]
!> \author Johannes Menzel
! **************************************************************************************************
   SUBROUTINE hfx_libheric_submit_shellset_quartets(ctx, x_data, atom_pairs_bra, atom_pairs_ket, atom_pair_ij, atom_pair_kl, &
                                                    bas_lai, bas_lbj, bas_lck, bas_ldl, &
                                                    ptr_p_1, ptr_p_2, ptr_p_3, ptr_p_4, swap_id, &
                                                    screen_kind_kl, pmax_atom, log10_eps_schwarz, do_p_screening, &
                                                    sorted_cells, cell, P_list, Q_list, n_quartets)
      TYPE(hfx_libheric_accelerator_context)               :: ctx
      TYPE(hfx_type), POINTER, INTENT(IN)                  :: x_data
      TYPE(hfx_libheric_atom_pair_list_type), INTENT(IN)   :: atom_pairs_bra, atom_pairs_ket
      TYPE(hfx_libheric_atom_pair_type), INTENT(IN)        :: atom_pair_ij, atom_pair_kl
      TYPE(hfx_libheric_basis_type), INTENT(IN)            :: bas_lai, bas_lbj, bas_lck, bas_ldl
      REAL(dp), DIMENSION(:, :), POINTER                   :: ptr_p_1, ptr_p_2, ptr_p_3, ptr_p_4
      REAL(dp), INTENT(IN)                                 :: screen_kind_kl, pmax_atom, log10_eps_schwarz
      INTEGER, INTENT(IN)                                  :: swap_id
      LOGICAL, INTENT(IN)                                  :: do_p_screening
      TYPE(hfx_libheric_cell_type), &
         DIMENSION(:), INTENT(IN)                          :: sorted_cells
      TYPE(cell_type), POINTER, INTENT(IN)                 :: cell
      TYPE(hfx_libheric_pgf_pair_list_type), INTENT(INOUT) :: P_list, Q_list
      INTEGER(int_8), INTENT(INOUT)                        :: n_quartets

      INTEGER                                              :: iset, jset, kset, lset, &
                                                              ishl, jshl, kshl, lshl
      INTEGER(int_8)                                       :: ij_set, kl_set
      INTEGER                                              :: B_off_idx, D_off_idx, Q_off_idx, P_idx, Q_idx
      REAL(dp)                                             :: ra(3), rb(3), rab2, rbb(3), rabb2, &
                                                              rc(3), rd(3), rcd2, rdd(3), rcdd2, &
                                                              P(3), Q(3), QQ(3), QQQ(3), PQ(3), &
                                                              rpq2, R_P, R_Q, R_c, PQ_R_c_dist2, &
                                                              temp(3), shift(3)
      INTEGER                                              :: B_base_off(3), D_base_off(3), Q_base_off(3), &
                                                              B_off(3), D_off(3), Q_off(3)
      LOGICAL                                              :: has_cutoff
      REAL(dp)                                             :: outer_set_ij_bound, outer_set_kl_bound, &
                                                              set_ij_bound, set_kl_bound, &
                                                              max_ij_bound, max_kl_bound, &
                                                              pgf_ij_bound, pgf_kl_bound, &
                                                              log10_pmax_entry, pmax_entry
      TYPE(hfx_libheric_pgf_pair_type)                     :: P_elem, Q_elem
      ! DELETE-BEFORE-PULL-REQUEST: quartet recorder, see hfx_helpers.F
      INTEGER(KIND=int_8)                                  :: qd_count, qd_fp, qd_pgsum
      INTEGER(KIND=int_8), DIMENSION(2)                    :: qd_img
      TYPE(hfx_screen_coeff_type), DIMENSION(:, :), &
         POINTER                                           :: model_pgf, model_R_pgf
      ASSOCIATE (ikind => atom_pair_ij%atom1%kind_idx, jkind => atom_pair_ij%atom2%kind_idx, &
                 kkind => atom_pair_kl%atom1%kind_idx, lkind => atom_pair_kl%atom2%kind_idx)
         ASSOCIATE (screen_coeffs_pgf => x_data%screen_funct_coeffs_pgf, &
                    radii_pgf => x_data%pair_dist_radii_pgf, &
                    coeffs_set_ij => x_data%screen_funct_coeffs_set(:, :, jkind, ikind), &
                    coeffs_set_kl => x_data%screen_funct_coeffs_set(:, :, lkind, kkind))

            ra = atom_pair_ij%atom1%R
            rb = atom_pair_ij%atom2%R
            rab2 = atom_pair_ij%dist2
            B_base_off = atom_pair_ij%atom2_off

            rc = atom_pair_kl%atom1%R
            rd = atom_pair_kl%atom2%R
            rcd2 = atom_pair_kl%dist2
            D_base_off = atom_pair_kl%atom2_off

            PQ_R_c_dist2 = HUGE(PQ_R_c_dist2)
            has_cutoff = .FALSE.
            IF (x_data%potential_parameter%potential_type == do_potential_truncated .OR. &
                x_data%potential_parameter%potential_type == do_potential_short .OR. &
                x_data%potential_parameter%potential_type == do_potential_mix_cl_trunc) THEN
               R_c = x_data%potential_parameter%cutoff_radius
               has_cutoff = .TRUE.
            END IF

            DO ij_set = atom_pair_ij%set_bounds(1), atom_pair_ij%set_bounds(2)
               iset = atom_pairs_bra%set_list(ij_set)%set1
               jset = atom_pairs_bra%set_list(ij_set)%set2
               ASSOCIATE (isetg => bas_lai%global_set(iset), jsetg => bas_lbj%global_set(jset))
                  outer_set_ij_bound = coeffs_set_ij(jsetg, isetg)%x(1)*rab2 + coeffs_set_ij(jsetg, isetg)%x(2)

                  IF (outer_set_ij_bound + screen_kind_kl + pmax_atom < log10_eps_schwarz) CYCLE
                  model_pgf => screen_coeffs_pgf(:, :, jsetg, isetg, jkind, ikind)
                  model_R_pgf => radii_pgf(:, :, jsetg, isetg, jkind, ikind)
                  CALL hfx_libheric_build_pgf_pair_list(atom_pair_ij, bas_lai, bas_lbj, iset, jset, &
                                                        model_pgf, model_R_pgf, &
                                                        screen_kind_kl, pmax_atom, log10_eps_schwarz, P_list)
                  IF (P_list%size == 0) CYCLE

                  DO kl_set = atom_pair_kl%set_bounds(1), atom_pair_kl%set_bounds(2)
                     kset = atom_pairs_ket%set_list(kl_set)%set1
                     lset = atom_pairs_ket%set_list(kl_set)%set2
                     ASSOCIATE (ksetg => bas_lck%global_set(kset), lsetg => bas_ldl%global_set(lset))
                        ! DELETE-BEFORE-PULL-REQUEST: quartet recorder, per set quadruple.
                        qd_count = 0_int_8
                        qd_fp = 0_int_8
                        qd_pgsum = 0_int_8
                        qd_img = 0_int_8
                        outer_set_kl_bound = coeffs_set_kl(lsetg, ksetg)%x(1)*rcd2 + coeffs_set_kl(lsetg, ksetg)%x(2)
                        IF (outer_set_ij_bound + outer_set_kl_bound + pmax_atom < log10_eps_schwarz) CYCLE
                        IF (do_p_screening) THEN
                           CALL get_pmax_val(ptr_p_1, ptr_p_2, ptr_p_3, ptr_p_4, isetg, jsetg, ksetg, lsetg, &
                                             log10_pmax_entry, swap_id)
                        ELSE
                           log10_pmax_entry = 0.0_dp
                        END IF
                        IF (outer_set_ij_bound + outer_set_kl_bound + log10_pmax_entry < log10_eps_schwarz) CYCLE
                        pmax_entry = 10**log10_pmax_entry
                        model_pgf => screen_coeffs_pgf(:, :, lsetg, ksetg, lkind, kkind)
                        model_R_pgf => radii_pgf(:, :, lsetg, ksetg, lkind, kkind)
                        CALL hfx_libheric_build_pgf_pair_list(atom_pair_kl, bas_lck, bas_ldl, kset, lset, &
                                                              model_pgf, model_R_pgf, &
                                                              outer_set_ij_bound, log10_pmax_entry, log10_eps_schwarz, Q_list)
                        IF (Q_list%size == 0) CYCLE
                        CALL hfx_libheric_set_set_ids(ctx, iset - 1, jset - 1, kset - 1, lset - 1, pmax_entry)

                        DO ishl = 1, bas_lai%nshell(iset)
                        DO jshl = 1, bas_lbj%nshell(jset)
                        DO kshl = 1, bas_lck%nshell(kset)
                        DO lshl = 1, bas_ldl%nshell(lset)
                           CALL hfx_libheric_set_shell_ids(ctx, ishl - 1, jshl - 1, kshl - 1, lshl - 1)
                           DO B_off_idx = 1, SIZE(sorted_cells)
                              max_ij_bound = coeffs_set_ij(jsetg, isetg)%x(1)*sorted_cells(B_off_idx)%dist2 + &
                                             coeffs_set_ij(jsetg, isetg)%x(2)
                              IF (max_ij_bound + outer_set_kl_bound + log10_pmax_entry < log10_eps_schwarz) EXIT
                              rbb = rb + sorted_cells(B_off_idx)%cell_r
                              rabb2 = (ra(1) - rbb(1))**2 + (ra(2) - rbb(2))**2 + (ra(3) - rbb(3))**2
                              set_ij_bound = coeffs_set_ij(jsetg, isetg)%x(1)*rabb2 + coeffs_set_ij(jsetg, isetg)%x(2)
                              IF (set_ij_bound + outer_set_kl_bound + log10_pmax_entry < log10_eps_schwarz) CYCLE
                              B_off = B_base_off + sorted_cells(B_off_idx)%cell
                              CALL hfx_libheric_set_B_offset(ctx, B_off(1), B_off(2), B_off(3))
                              DO D_off_idx = 1, SIZE(sorted_cells)
                                 max_kl_bound = coeffs_set_kl(lsetg, ksetg)%x(1)*sorted_cells(D_off_idx)%dist2 + &
                                                coeffs_set_kl(lsetg, ksetg)%x(2)
                                 IF (set_ij_bound + max_kl_bound + log10_pmax_entry < log10_eps_schwarz) EXIT
                                 rdd = rd + sorted_cells(D_off_idx)%cell_r
                                 rcdd2 = (rc(1) - rdd(1))**2 + (rc(2) - rdd(2))**2 + (rc(3) - rdd(3))**2
                                 set_kl_bound = coeffs_set_kl(lsetg, ksetg)%x(1)*rcdd2 + coeffs_set_kl(lsetg, ksetg)%x(2)
                                 IF (set_ij_bound + set_kl_bound + log10_pmax_entry < log10_eps_schwarz) CYCLE
                                 D_off = D_base_off + sorted_cells(D_off_idx)%cell
                                 CALL hfx_libheric_set_D_offset(ctx, D_off(1), D_off(2), D_off(3))
                                 DO P_idx = 1, P_list%size
                                    P_elem = P_list%pair_list(P_idx)
                                    pgf_ij_bound = P_elem%pgf_model%x(1)*rabb2 + P_elem%pgf_model%x(2)
                                    IF (pgf_ij_bound + set_kl_bound + log10_pmax_entry < log10_eps_schwarz) CYCLE
                                    P = (P_elem%zet1*ra + P_elem%zet2*rbb)*P_elem%oozet12
                                    R_P = MAX(0.0_dp, P_elem%R_model%x(1)*rabb2 + P_elem%R_model%x(2))
                                    DO Q_idx = 1, Q_list%size
                                       Q_elem = Q_list%pair_list(Q_idx)
                                       pgf_kl_bound = Q_elem%pgf_model%x(1)*rcdd2 + Q_elem%pgf_model%x(2)
                                       IF (pgf_ij_bound + pgf_kl_bound + log10_pmax_entry < log10_eps_schwarz) CYCLE
                                       Q = (Q_elem%zet1*rc + Q_elem%zet2*rdd)*Q_elem%oozet12
                                       R_Q = MAX(0.0_dp, Q_elem%R_model%x(1)*rcdd2 + Q_elem%R_model%x(2))
                                       IF (x_data%periodic_parameter%do_periodic) THEN
                                          temp = P - Q
                                          PQ = pbc(temp, cell)
                                          shift = -PQ + temp
                                          temp = MATMUL(cell%h_inv, shift)
                                          Q_base_off = [NINT(temp(1)), NINT(temp(2)), NINT(temp(3))]
                                       ELSE
                                          PQ = P - Q
                                          shift = 0.0
                                          Q_base_off = 0
                                       END IF
                                       QQ = Q + shift
                                       rpq2 = PQ(1)**2 + PQ(2)**2 + PQ(3)**2
                                       IF (has_cutoff) PQ_R_c_dist2 = (R_P + R_Q + R_c)**2
                                       IF (rpq2 > PQ_R_c_dist2) CYCLE
                                       CALL hfx_libheric_set_exponent_ids(ctx, P_elem%pgf1 - 1, P_elem%pgf2 - 1, &
                                                                               Q_elem%pgf1 - 1, Q_elem%pgf2 - 1)
                                       DO Q_off_idx = 1, SIZE(sorted_cells)
                                          IF (sorted_cells(Q_off_idx)%dist2 > PQ_R_c_dist2) EXIT
                                          CALL hfx_qdump_probe_visit()
                                          QQQ = QQ + sorted_cells(Q_off_idx)%cell_r!x_data%neighbor_cells(Q_off_idx)%cell_r
                                          PQ = P - QQQ
                                          rpq2 = PQ(1)**2 + PQ(2)**2 + PQ(3)**2
                                          IF (rpq2 > PQ_R_c_dist2) CYCLE
                                          Q_off = Q_base_off + sorted_cells(Q_off_idx)%cell
                                          CALL hfx_libheric_set_Q_offset(ctx, Q_off(1), Q_off(2), Q_off(3))
                                          CALL hfx_libheric_submit_peri(ctx)
                                          n_quartets = n_quartets + 1
                                          CALL hfx_qdump_probe_admit(sorted_cells(Q_off_idx)%dist2 > 0.0_dp)
                                          ! DELETE-BEFORE-PULL-REQUEST: quartet recorder. One quartet
                                          ! per image that survived the distance test, which is the
                                          ! unit coulomb4 counts its nproducts in.
                                          qd_count = qd_count + 1_int_8
                                          qd_fp = qd_fp + hfx_qdump_member(P_elem%pgf1, P_elem%pgf2, &
                                                                           Q_elem%pgf1, Q_elem%pgf2)
                                          qd_pgsum = qd_pgsum + P_elem%pgf1 + P_elem%pgf2 + &
                                                     Q_elem%pgf1 + Q_elem%pgf2
                                          ! DELETE-BEFORE-PULL-REQUEST: which image this quartet is.
                                          ! The CD pair is written the way four_center forms it - pbc
                                          ! shift first, then the Q_off cell - because that is the one
                                          ! order in which the two backends' positions mean the same.
                                          IF (x_data%periodic_parameter%do_periodic) THEN
                                             qd_img = qd_img + hfx_qdump_image( &
                                                cell%h_inv, &
                                                RESHAPE([ra, rbb, (rc + shift) + &
                                                         sorted_cells(Q_off_idx)%cell_r, &
                                                         (rdd + shift) + &
                                                         sorted_cells(Q_off_idx)%cell_r], [3, 4]))
                                          END IF
                                       END DO
                                    END DO
                                 END DO
                              END DO
                           END DO
                        END DO
                        END DO
                        END DO
                        END DO
                        ! DELETE-BEFORE-PULL-REQUEST: one record per atom quartet and set quadruple.
                        ! The sets are written in the per-kind numbering the libint path uses, not the
                        ! per-(kind, l) numbering this kernel enumerates in; the atoms carry their
                        ! global particle-set indices, which is why the kinds are not recorded too.
                        CALL hfx_qdump_record( &
                           [atom_pair_ij%atom1%atom_idx, atom_pair_ij%atom2%atom_idx, &
                            atom_pair_kl%atom1%atom_idx, atom_pair_kl%atom2%atom_idx], &
                           [isetg, jsetg, ksetg, lsetg], count=qd_count, fp=qd_fp, &
                           pgsum=qd_pgsum, img=qd_img)
                     END ASSOCIATE
                  END DO
               END ASSOCIATE
            END DO
         END ASSOCIATE
      END ASSOCIATE
   END SUBROUTINE hfx_libheric_submit_shellset_quartets

! DELETE-BEFORE-PULL-REQUEST: test-only checker. Delete this routine together with its CALL in
! hfx_libheric_integrate_four_center; no production code calls it. Riding into
! libheric-interface-minimal is fine, into an upstream pull request it is not.
!
! **************************************************************************************************
!> BRANCH-ONLY TEST HARNESS (basis-verify): verification scaffolding, delete before any pull request.
!>
!> Checks that basis_parameter_l is a lossless re-packing of basis_parameter:
!>  - the (kind,l) tables PARTITION the basis: every shell of every set appears in exactly one table,
!>    for its own l, once - so a shell silently dropped by a too small l_max, or one placed in the
!>    wrong table, is caught;
!>  - the payload is identical after the index remap: npgf, nsgf, nshell, first_sgf, zet, gcc and the
!>    sphi coset windows reached through both layouts' offsets;
!>  - radii are NOT compared (a per-l subset legitimately has smaller radii, ADR-0004 D15), and the
!>    trailing sphi column produced by the post-incremented sgf_ctr is reported, not judged.
!>
!> Prints one HFXBASISVERIFY line per call, one HFXBASISKIND line per kind, up to 8 HFXBASISFAIL
!> lines. Never aborts, so a failure shows up only as HFXBASISFAIL lines in the .scfLog: a checked run has
!> to be read, it cannot be told apart from a clean one by its exit status.
! **************************************************************************************************
   SUBROUTINE hfx_libheric_verify_basis_tables(basis_parameter, basis_parameter_l, l_max, irep, ispin)

      TYPE(hfx_basis_type), DIMENSION(:), POINTER, INTENT(IN) :: basis_parameter
      TYPE(hfx_libheric_basis_type), DIMENSION(:, :), &
         ALLOCATABLE, INTENT(IN)                              :: basis_parameter_l
      INTEGER, INTENT(IN)                                      :: l_max
      INTEGER, INTENT(IN)                                      :: irep
      INTEGER, INTENT(IN)                                      :: ispin

      INTEGER :: col_red, col_src, first_pgf, first_pgf_red, isgf, ishl, ishl_red, iset, &
                 iset_red, ikind, ipgf, l, l_max_src, max_shl_src, n_detail, n_mis, &
                 n_shl_expect, n_sgf_expect, n_set_src, n_shell_tot, n_sgf_tot, n_mixed, &
                 n_mixed_kind, n_kind, sgf_sum_l, shl_sum_l, tail_cols, tail_cols_lo, tail_cols_hi
      LOGICAL, DIMENSION(:, :), ALLOCATABLE :: seen
      REAL(dp) :: maxdiff, maxdiff_all, tail_max_all
      CHARACTER(LEN=4) :: verdict
      CHARACTER(LEN=400) :: line
      !> One A descriptor per label, one value per A: the two counts are then trivially checkable.
      CHARACTER(LEN=*), PARAMETER :: fmt_kind = '(A,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,ES9.2)'
      CHARACTER(LEN=*), PARAMETER :: fmt_verify = &
                                     '(A,A,I0,A,I0,A,A,A,I0,A,I0,A,I0,A,I0,A,I0,A,ES13.5E2,A,I0,A,I0,A,ES13.5E2)'

      n_kind = SIZE(basis_parameter)
      n_mis = 0
      n_detail = 0
      n_mixed = 0
      maxdiff_all = 0.0_dp
      tail_max_all = 0.0_dp
      tail_cols_lo = 0
      tail_cols_hi = 0

      IF (.NOT. ALLOCATED(basis_parameter_l)) THEN
         WRITE (line, '(A,A,I0,A,I0,A,A)') 'HFXBASISVERIFY', ' irep=', irep, ' ispin=', ispin, &
            ' verdict=', 'FAIL tables not allocated'
         PRINT '(A)', TRIM(line)
         RETURN
      END IF

      DO ikind = 1, n_kind
         ASSOCIATE (src => basis_parameter(ikind))

            n_set_src = src%nset
            n_shell_tot = SUM(src%nshell(1:n_set_src))
            n_sgf_tot = src%nsgf_total
            l_max_src = MAXVAL(src%lmax(1:n_set_src))
            max_shl_src = MAXVAL(src%nshell(1:n_set_src))
            ALLOCATE (seen(max_shl_src, n_set_src), SOURCE=.FALSE.)
            n_mixed_kind = 0
            DO iset = 1, n_set_src
               IF (src%lmin(iset) < src%lmax(iset)) n_mixed_kind = n_mixed_kind + 1
            END DO
            n_mixed = n_mixed + n_mixed_kind

            sgf_sum_l = 0
            shl_sum_l = 0
            DO l = 0, l_max
               sgf_sum_l = sgf_sum_l + basis_parameter_l(ikind, l)%nsgf_total
               shl_sum_l = shl_sum_l + basis_parameter_l(ikind, l)%nshellsets
            END DO
            IF (sgf_sum_l /= n_sgf_tot) CALL report_fail(ikind, l_max, 0, 0, &
                                                         'SUM(nsgf_total over l) != nsgf_total')
            IF (shl_sum_l /= n_shell_tot) CALL report_fail(ikind, l_max, 0, 0, &
                                                           'SUM(nshellsets over l) != nshell total')

            DO l = 0, l_max
               ASSOCIATE (bp => basis_parameter_l(ikind, l))

                  tail_cols = SIZE(bp%sphi, 2) - bp%nsgf_total
                  tail_cols_lo = MIN(tail_cols_lo, tail_cols)
                  tail_cols_hi = MAX(tail_cols_hi, tail_cols)
                  IF (SIZE(bp%sphi, 2) > bp%nsgf_total .AND. SIZE(bp%sphi, 1) > 0) THEN
                     tail_max_all = MAX(tail_max_all, MAXVAL(ABS(bp%sphi(:, bp%nsgf_total + 1:))))
                  END IF

                  DO iset_red = 1, bp%nset
                     iset = bp%global_set(iset_red)
                     IF (iset < 1 .OR. iset > n_set_src) THEN
                        CALL report_fail(ikind, l, iset_red, 0, 'global_set out of range')
                        CYCLE
                     END IF
                     IF (.NOT. (src%lmin(iset) <= l .AND. l <= src%lmax(iset))) THEN
                        CALL report_fail(ikind, l, iset, 0, 'set does not span this l')
                     END IF
                     IF (bp%npgf(iset_red) /= src%npgf(iset)) THEN
                        CALL report_fail(ikind, l, iset, 0, 'npgf differs')
                     END IF

                     n_shl_expect = 0
                     DO ishl = 1, src%nshell(iset)
                        IF (src%nl(ishl, iset) == l) n_shl_expect = n_shl_expect + 1
                     END DO
                     IF (bp%nshell(iset_red) /= n_shl_expect) THEN
                        CALL report_fail(ikind, l, iset, 0, 'nshell differs')
                     END IF
                     n_sgf_expect = n_shl_expect*nso(l)
                     IF (bp%nsgf(iset_red) /= n_sgf_expect) THEN
                        CALL report_fail(ikind, l, iset, 0, 'nsgf differs')
                     END IF

                     IF (bp%npgf(iset_red) > 0) THEN
                        maxdiff = MAXVAL(ABS(bp%zet(1:bp%npgf(iset_red), iset_red) &
                                             - src%zet(1:bp%npgf(iset_red), iset)))
                        maxdiff_all = MAX(maxdiff_all, maxdiff)
                     END IF

                     DO ishl_red = 1, bp%nshell(iset_red)
                        ishl = bp%global_shl(ishl_red, iset_red)
                        IF (ishl < 1 .OR. ishl > src%nshell(iset)) THEN
                           CALL report_fail(ikind, l, iset, ishl_red, 'global_shl out of range')
                           CYCLE
                        END IF
                        IF (src%nl(ishl, iset) /= l) THEN
                           CALL report_fail(ikind, l, iset, ishl, 'shell l != table l')
                        END IF
                        IF (seen(ishl, iset)) THEN
                           CALL report_fail(ikind, l, iset, ishl, 'shell covered twice')
                        END IF
                        seen(ishl, iset) = .TRUE.

                        IF (bp%npgf(iset_red) > 0) THEN
                           maxdiff = MAXVAL(ABS(bp%gcc(1:bp%npgf(iset_red), ishl_red, iset_red) &
                                                - src%gcc(1:bp%npgf(iset_red), ishl, iset)))
                           maxdiff_all = MAX(maxdiff_all, maxdiff)

                           DO isgf = 0, nso(l) - 1
                              col_red = bp%first_sgf(ishl_red, iset_red) + isgf
                              col_src = src%first_sgf(ishl, iset) + isgf
                              IF (col_red < 1 .OR. col_red > SIZE(bp%sphi, 2) .OR. &
                                  col_src < 1 .OR. col_src > SIZE(src%sphi, 2)) THEN
                                 CALL report_fail(ikind, l, iset, ishl, 'sphi column out of range')
                                 CYCLE
                              END IF
                              DO ipgf = 1, bp%npgf(iset_red)
                                 first_pgf_red = 1 + (ipgf - 1)*nco(l)
                                 first_pgf = 1 + (ipgf - 1)*ncoset(src%lmax(iset)) + ncoset(l - 1)
                                 IF (first_pgf_red + nco(l) - 1 > SIZE(bp%sphi, 1) .OR. &
                                     first_pgf + nco(l) - 1 > SIZE(src%sphi, 1)) THEN
                                    CALL report_fail(ikind, l, iset, ishl, &
                                                     'sphi row out of range')
                                    CYCLE
                                 END IF
                                 maxdiff = MAXVAL(ABS(bp%sphi(first_pgf_red: &
                                                              first_pgf_red + nco(l) - 1, &
                                                              col_red) &
                                                      - src%sphi(first_pgf:first_pgf + nco(l) - 1, &
                                                                 col_src)))
                                 maxdiff_all = MAX(maxdiff_all, maxdiff)
                              END DO
                           END DO
                        END IF
                     END DO
                  END DO
               END ASSOCIATE
            END DO

            DO iset = 1, n_set_src
               DO ishl = 1, src%nshell(iset)
                  IF (.NOT. seen(ishl, iset)) THEN
                     IF (src%nl(ishl, iset) > l_max) THEN
                        CALL report_fail(ikind, src%nl(ishl, iset), iset, ishl, &
                                         'shell l exceeds l_max, silently dropped')
                     ELSE
                        CALL report_fail(ikind, src%nl(ishl, iset), iset, ishl, &
                                         'shell covered by no table')
                     END IF
                  END IF
               END DO
            END DO
            DEALLOCATE (seen)

            WRITE (line, fmt_kind) 'HFXBASISKIND', ' irep=', irep, ' kind=', ikind, ' nset=', &
               n_set_src, ' shell=', n_shell_tot, ' sgf=', n_sgf_tot, ' lmax_basis=', l_max_src, &
               ' mixed_sets=', n_mixed_kind, ' kind_radius=', src%kind_radius
            PRINT '(A)', TRIM(line)

         END ASSOCIATE
      END DO

      IF (n_mis == 0 .AND. maxdiff_all == 0.0_dp) THEN
         verdict = 'PASS'
      ELSE
         verdict = 'FAIL'
      END IF
      WRITE (line, fmt_verify) 'HFXBASISVERIFY', ' irep=', irep, ' ispin=', ispin, ' verdict=', &
         TRIM(verdict), ' mismatches=', n_mis, ' kind=', n_kind, ' mixed_sets=', n_mixed, &
         ' tables=', n_kind*(l_max + 1), ' l_max=', l_max, ' maxdiff=', maxdiff_all, &
         ' tail_lo=', tail_cols_lo, ' tail_hi=', tail_cols_hi, ' tail_max=', tail_max_all
      PRINT '(A)', TRIM(line)

   CONTAINS

! **************************************************************************************************
!> Count a mismatch and itemise the first few
      SUBROUTINE report_fail(ikind, l, iset, ishl, what)
         INTEGER, INTENT(IN) :: ikind, l, iset, ishl
         CHARACTER(LEN=*), INTENT(IN) :: what

         n_mis = n_mis + 1
         IF (n_detail < 8) THEN
            n_detail = n_detail + 1
            WRITE (line, '(A,4(1X,A,I0),1X,A,A)') 'HFXBASISFAIL', 'kind=', ikind, ' l=', l, &
               ' set=', iset, ' shl=', ishl, '->', TRIM(what)
            PRINT '(A)', TRIM(line)
         END IF
      END SUBROUTINE report_fail

   END SUBROUTINE hfx_libheric_verify_basis_tables
   ! DELETE-BEFORE-PULL-REQUEST: end of the test-only checker; its header states the full deletion set.

! **************************************************************************************************
!> \brief DELETE-BEFORE-PULL-REQUEST: pair-list equivalence check (test only, see D5).
!> \param basis_parameter master's per-kind tables, needed by the reference build_pair_list call ...
!> \param basis_parameter_l libheric's per-kind per-l tables, the input of the builder under test ...
!> \param l_max highest l in basis_parameter_l ...
!> \param kind_of the kind index of every atom ...
!> \param particle_set the atoms, positions in atomic units ...
!> \param do_periodic whether to wrap separations into the cell ...
!> \param screen_coeffs_set kind/set screening bounds, indexed by kind-level set number ...
!> \param screen_coeffs_kind kind screening bounds ...
!> \param log10_eps_schwarz log10 of the Schwarz threshold ...
!> \param cell the simulation cell ...
!> \param max_set_global the largest number of sets of any kind ...
!> \param atom_pairs the per-(la, lb) lists built by the kernel, the object under test ...
!> \param irep the replica index, only for the report ...
!> \param ispin the spin index, only for the report ...
!>
!> Builds the atom and set pair lists twice over the *whole* system -- once with the reference
!> build_pair_list(i_start=1, i_end=natom, j_start=1, j_end=natom) with density screening disabled, and once
!> with the per-l hfx_libheric_build_atom_pair_lists -- and checks that the per-l lists cover the reference.
!> The two lists are related through hfx_libheric_basis_type%global_set, which maps the reduced set numbering
!> of a (kind, l) block back to master's kind-level numbering, and that relation is **many to many**:
!> hfx_libheric_create_basis_types emits one per-l set for every l in [lmin(iset), lmax(iset)] and a master
!> set is grouped by exponent, so one set legitimately carries shells of several l (basis_parameter%nsf
!> counts them per l in %nsgfl). Positions therefore cannot be computed arithmetically -- same-l sets need
!> not be contiguous -- so the check inverts %global_set into lset_of(kind, l, iset) and compares members.
!>  - every surviving reference set pair (iset, jset) of an atom pair must be present as the set pair
!>    (lset_of(ikind, la, iset), lset_of(jkind, lb, jset)) in the block atom_pairs(lb, la) -- the builder
!>    stores the (la, lb) block at atom_pairs(lb, la) -- for **every** la and lb that has an image, which is
!>    the coverage statement, and it subsumes atom-pair coverage because a set pair can only be found in an
!>    atom pair that is there;
!>  - the converse: every per-l set pair must map back through %global_set to a set pair the reference
!>    emitted for the same atom pair, and the two totals must be equal, which is what makes the per-l lists a
!>    cover rather than a superset;
!>  - lset_of must be one-to-one (dup_images) and its non-zero pattern must match master's own %nsgfl
!>    (nsgfl_mismatch), which pins the per-l split to master's per-l shell counts rather than to itself;
!>  - a reference element whose set pairs are *all* screened is legitimately absent from the per-l lists,
!>    since the builder drops atom pairs with an empty set list; those are counted as all_screened.
!> The reference is fed an atom-pair mask of .TRUE.: build_pair_list re-applies the very kind-level test that
!> build_atomic_pair_list uses (same coefficients, same threshold, and pmax_blocks is 0 here), so an all-.TRUE.
!> mask yields exactly the list a freshly built mask would, without depending on the cached one being current.
!> Prints one HFXPAIRLIST line and up to 8 HFXPAIRFAIL lines; never aborts.
! **************************************************************************************************
   SUBROUTINE hfx_libheric_verify_pair_lists(basis_parameter, basis_parameter_l, l_max, kind_of, &
                                             particle_set, do_periodic, screen_coeffs_set, &
                                             screen_coeffs_kind, log10_eps_schwarz, cell, &
                                             max_set_global, atom_pairs, irep, ispin)

      TYPE(hfx_basis_type), DIMENSION(:), POINTER, &
         INTENT(IN)                                       :: basis_parameter
      TYPE(hfx_libheric_basis_type), DIMENSION(:, :), &
         ALLOCATABLE, INTENT(IN)                          :: basis_parameter_l
      INTEGER, INTENT(IN)                                :: l_max
      INTEGER, DIMENSION(:), INTENT(IN)                  :: kind_of
      TYPE(particle_type), DIMENSION(:), POINTER, &
         INTENT(IN)                                       :: particle_set
      LOGICAL, INTENT(IN)                                :: do_periodic
      TYPE(hfx_screen_coeff_type), DIMENSION(:, :, :, :), &
         POINTER, INTENT(IN)                              :: screen_coeffs_set
      TYPE(hfx_screen_coeff_type), DIMENSION(:, :), &
         POINTER, INTENT(IN)                              :: screen_coeffs_kind
      REAL(KIND=dp), INTENT(IN)                          :: log10_eps_schwarz
      TYPE(cell_type), POINTER                           :: cell
      INTEGER, INTENT(IN)                                :: max_set_global
      TYPE(hfx_libheric_atom_pair_list_type), DIMENSION(:, :), &
         ALLOCATABLE, INTENT(IN)                         :: atom_pairs
      INTEGER, INTENT(IN)                                :: irep
      INTEGER, INTENT(IN)                                :: ispin

      INTEGER :: i_match, i_element, iatom, ikind, il, iset, iset_l, jatom, jkind, jset, jset_l, k_set, &
                 la, lb, n_absent, n_all, n_all_screened, n_detail, n_dup_images, &
                 n_found, n_l_sets, n_missing, n_nsgfl, n_ref_atoms, n_ref_sets, n_unexpected, &
                 natom, nkind
      INTEGER(int_8) :: ilo, ihi
      LOGICAL, ALLOCATABLE, DIMENSION(:, :) :: all_pairs
      LOGICAL, ALLOCATABLE, DIMENSION(:, :, :, :) :: ref_mask
      CHARACTER(LEN=6) :: verdict
      CHARACTER(LEN=500) :: line
      REAL(KIND=dp) :: coeffs_kind_max0, pmax_blocks
      TYPE(pair_list_type) :: list_ref
      TYPE(pair_set_list_type), ALLOCATABLE, DIMENSION(:) :: set_list_ref
      INTEGER, ALLOCATABLE, DIMENSION(:, :, :) :: lset_of

      natom = SIZE(kind_of)
      nkind = SIZE(basis_parameter)
      n_absent = 0
      n_all = 0
      n_all_screened = 0
      n_detail = 0
      n_dup_images = 0
      n_found = 0
      n_l_sets = 0
      n_missing = 0
      n_nsgfl = 0
      n_ref_atoms = 0
      n_ref_sets = 0
      n_unexpected = 0
      ! The reference is asked for the whole system in one call, so set_list must hold the set pairs of every
      ! atom pair: master sizes it (max_set*block_size)**2 per block, here block_size is effectively natom.
      ALLOCATE (all_pairs(natom, natom), lset_of(nkind, 0:l_max, max_set_global), &
                ref_mask(natom, natom, max_set_global, max_set_global), &
                set_list_ref((max_set_global*natom)**2))
      all_pairs = .TRUE.
      lset_of = 0
      ref_mask = .FALSE.
      coeffs_kind_max0 = MAXVAL(screen_coeffs_kind(:, :)%x(2))
      pmax_blocks = 0.0_dp
      ! list%elements is fixed at max_atom_block**2, which a single whole-system call can overflow; refuse
      ! rather than let build_pair_list write past it.
      IF (natom*(natom + 1)/2 > SIZE(list_ref%elements)) THEN
         WRITE (line, '(A,2(1X,A,I0),1X,A,A,1X,A,I0)') 'HFXPAIRLIST', 'irep=', irep, 'ispin=', ispin, &
            'verdict=', 'SKIP', 'natom=', natom, 'reason=', 'reference list capacity exceeded'
         PRINT '(A)', TRIM(line)
         DEALLOCATE (all_pairs, lset_of, ref_mask, set_list_ref)
         RETURN
      END IF

      ! Invert %global_set: lset_of(ikind, l, iset) is the reduced set of the (ikind, l) block that stands for
      ! master's kind-level set iset, 0 where this kind has nothing of that l. Positions are never computed,
      ! because a kind-level set spans every l in [lmin, lmax] and same-l sets are not contiguous.
      DO ikind = 1, nkind
         DO il = 0, l_max
            DO k_set = 1, basis_parameter_l(ikind, il)%nset
               iset = basis_parameter_l(ikind, il)%global_set(k_set)
               IF (iset < 1 .OR. iset > max_set_global) THEN
                  n_unexpected = n_unexpected + 1
                  CALL report_pair_fail(ikind, iset, il, k_set, 'global_set out of range', n_detail)
                  CYCLE
               END IF
               IF (lset_of(ikind, il, iset) /= 0) n_dup_images = n_dup_images + 1
               lset_of(ikind, il, iset) = k_set
            END DO
         END DO
      END DO
      ! Pin the split to master's own per-l shell counts rather than to itself: a (kind, l) image must exist
      ! exactly when that kind's set iset carries a shell of angular momentum l.
      DO ikind = 1, nkind
         IF (.NOT. ASSOCIATED(basis_parameter(ikind)%nsgfl)) CYCLE
         DO iset = 1, MIN(basis_parameter(ikind)%nset, max_set_global)
            DO il = 0, MIN(l_max, UBOUND(basis_parameter(ikind)%nsgfl, 1))
               IF ((lset_of(ikind, il, iset) > 0) .NEQV. &
                   (basis_parameter(ikind)%nsgfl(il, iset) > 0)) THEN
                  n_nsgfl = n_nsgfl + 1
                  CALL report_pair_fail(ikind, iset, il, 0, 'image disagrees with nsgfl', n_detail)
               END IF
            END DO
         END DO
      END DO

      ! the reference: one call over all atoms, density screening off, exactly as requested
      CALL build_pair_list(natom, list_ref, set_list_ref, 1, natom, 1, natom, kind_of, basis_parameter, &
                           particle_set, do_periodic, screen_coeffs_set, screen_coeffs_kind, &
                           coeffs_kind_max0, log10_eps_schwarz, cell, pmax_blocks, all_pairs)

      ! Collect what the reference kept, as a mask over kind-level set pairs. An element whose set pairs all
      ! screened out has an empty bounds slice; the builder legitimately drops such an atom pair, so it is
      ! counted rather than compared.
      n_ref_atoms = list_ref%n_element
      DO i_element = 1, n_ref_atoms
         IF (list_ref%elements(i_element)%set_bounds(1) > &
             list_ref%elements(i_element)%set_bounds(2)) THEN
            n_all_screened = n_all_screened + 1
            CYCLE
         END IF
         iatom = list_ref%elements(i_element)%pair(1)
         jatom = list_ref%elements(i_element)%pair(2)
         IF (iatom < 1 .OR. iatom > natom .OR. jatom < 1 .OR. jatom > natom) CYCLE
         DO k_set = list_ref%elements(i_element)%set_bounds(1), &
            list_ref%elements(i_element)%set_bounds(2)
            iset = set_list_ref(k_set)%pair(1)
            jset = set_list_ref(k_set)%pair(2)
            IF (iset < 1 .OR. iset > max_set_global .OR. jset < 1 .OR. jset > max_set_global) THEN
               n_unexpected = n_unexpected + 1
               CALL report_pair_fail(iatom, jatom, iset, jset, 'reference set out of range', n_detail)
               CYCLE
            END IF
            ref_mask(iatom, jatom, iset, jset) = .TRUE.
            n_ref_sets = n_ref_sets + 1
         END DO
      END DO

      ! Coverage: every set pair the reference kept must reappear, under its %global_set image, in every
      ! (la, lb) block that has an image of it. Finding the set pair proves the atom pair is there too, so
      ! atom-pair coverage needs no separate test.
      DO i_element = 1, n_ref_atoms
         IF (list_ref%elements(i_element)%set_bounds(1) > &
             list_ref%elements(i_element)%set_bounds(2)) CYCLE
         iatom = list_ref%elements(i_element)%pair(1)
         jatom = list_ref%elements(i_element)%pair(2)
         ikind = kind_of(iatom)
         jkind = kind_of(jatom)
         IF (iatom < 1 .OR. iatom > natom .OR. jatom < 1 .OR. jatom > natom) CYCLE
         DO k_set = list_ref%elements(i_element)%set_bounds(1), &
            list_ref%elements(i_element)%set_bounds(2)
            iset = set_list_ref(k_set)%pair(1)
            jset = set_list_ref(k_set)%pair(2)
            IF (iset < 1 .OR. iset > max_set_global .OR. jset < 1 .OR. jset > max_set_global) CYCLE
            DO la = 0, l_max
               iset_l = lset_of(ikind, la, iset)
               IF (iset_l == 0) CYCLE
               DO lb = 0, l_max
                  jset_l = lset_of(jkind, lb, jset)
                  IF (jset_l == 0) CYCLE
                  n_all = n_all + 1
                  ! the builder stores the (la, lb) block transposed, at atom_pairs(lb, la)
                  i_match = find_atom_pair(atom_pairs(lb, la), iatom, jatom)
                  IF (i_match == 0) THEN
                     n_absent = n_absent + 1
                     CALL report_pair_fail(iatom, jatom, la, lb, 'atom pair absent from per-l list', &
                                           n_detail)
                     CYCLE
                  END IF
                  ilo = atom_pairs(lb, la)%atom_list(i_match)%set_bounds(1)
                  ihi = atom_pairs(lb, la)%atom_list(i_match)%set_bounds(2)
                  IF (find_set_pair(atom_pairs(lb, la), ilo, ihi, iset_l, jset_l) == 0) THEN
                     n_missing = n_missing + 1
                     CALL report_pair_fail(iatom, jatom, la, lb, 'set pair absent from per-l list', &
                                           n_detail)
                  ELSE
                     n_found = n_found + 1
                  END IF
               END DO
            END DO
         END DO
      END DO

      ! No superset: every per-l set pair must map back through %global_set to a set pair the reference kept
      ! for the same atom pair. Together with the totals this says "cover", not "superset".
      DO la = 0, l_max
         DO lb = 0, l_max
            ASSOCIATE (ll_list => atom_pairs(lb, la))
               DO i_element = 1, INT(ll_list%atom_list_size)
                  iatom = ll_list%atom_list(i_element)%atom1%atom_idx
                  jatom = ll_list%atom_list(i_element)%atom2%atom_idx
                  IF (iatom < 1 .OR. iatom > natom .OR. jatom < 1 .OR. jatom > natom) CYCLE
                  ikind = kind_of(iatom)
                  jkind = kind_of(jatom)
                  DO ilo = ll_list%atom_list(i_element)%set_bounds(1), &
                     ll_list%atom_list(i_element)%set_bounds(2)
                     iset_l = ll_list%set_list(ilo)%set1
                     jset_l = ll_list%set_list(ilo)%set2
                     n_l_sets = n_l_sets + 1
                     IF (iset_l < 1 .OR. jset_l < 1 .OR. &
                         iset_l > SIZE(basis_parameter_l(ikind, la)%global_set) .OR. &
                         jset_l > SIZE(basis_parameter_l(jkind, lb)%global_set)) THEN
                        n_unexpected = n_unexpected + 1
                        CALL report_pair_fail(iatom, jatom, la, lb, 'per-l set out of range', n_detail)
                        CYCLE
                     END IF
                     iset = basis_parameter_l(ikind, la)%global_set(iset_l)
                     jset = basis_parameter_l(jkind, lb)%global_set(jset_l)
                     IF (iset < 1 .OR. jset < 1 .OR. iset > max_set_global .OR. &
                         jset > max_set_global .OR. .NOT. ref_mask(iatom, jatom, iset, jset)) THEN
                        n_unexpected = n_unexpected + 1
                        CALL report_pair_fail(iatom, jatom, la, lb, 'per-l set pair not in reference', &
                                              n_detail)
                     END IF
                  END DO
               END DO
            END ASSOCIATE
         END DO
      END DO

      verdict = 'PASS'
      IF (n_absent /= 0 .OR. n_missing /= 0 .OR. n_unexpected /= 0 .OR. &
          n_dup_images /= 0 .OR. n_nsgfl /= 0) verdict = 'FAIL'
      ! expect == found == per_l_sets states the cover is exact, not merely a superset
      WRITE (line, '(A,2(1X,A,I0),1X,A,A,14(1X,A,I0))') 'HFXPAIRLIST', 'irep=', irep, 'ispin=', ispin, &
         'verdict=', TRIM(verdict), 'ref_atoms=', n_ref_atoms, 'ref_sets=', n_ref_sets, &
         'expect=', n_all, 'found=', n_found, 'per_l_sets=', n_l_sets, 'absent=', n_absent, &
         'missing=', n_missing, 'unexpected=', n_unexpected, 'dup_images=', n_dup_images, &
         'nsgfl_mismatch=', n_nsgfl, 'all_screened=', n_all_screened, 'natom=', natom, &
         'l_max=', l_max, 'max_set=', max_set_global
      PRINT '(A)', TRIM(line)

      ! atom_pairs belongs to the caller, which also frees it
      DEALLOCATE (all_pairs, lset_of, ref_mask, set_list_ref)

   CONTAINS

! **************************************************************************************************
!> Count a mismatch and itemise the first few
      SUBROUTINE report_pair_fail(i1, i2, i3, i4, what, n_detail)
         INTEGER, INTENT(IN) :: i1
         INTEGER, INTENT(IN) :: i2
         INTEGER, INTENT(IN) :: i3
         INTEGER, INTENT(IN) :: i4
         CHARACTER(LEN=*), INTENT(IN) :: what
         INTEGER, INTENT(INOUT) :: n_detail
         IF (n_detail < 8) THEN
            n_detail = n_detail + 1
            WRITE (line, '(A,4(1X,A,I0),1X,A,A)') 'HFXPAIRFAIL', 'i=', i1, 'j=', i2, &
               'la=', i3, 'lb=', i4, '->', TRIM(what)
            PRINT '(A)', TRIM(line)
         END IF
      END SUBROUTINE report_pair_fail

! **************************************************************************************************
!> Index of the atom pair (iatom, jatom) in one per-l list, 0 if absent
      INTEGER FUNCTION find_atom_pair(pair_list, iatom, jatom)

         TYPE(hfx_libheric_atom_pair_list_type), INTENT(IN) :: pair_list
         INTEGER, INTENT(IN) :: iatom
         INTEGER, INTENT(IN) :: jatom

         INTEGER :: i

         find_atom_pair = 0
         IF (.NOT. ALLOCATED(pair_list%atom_list)) RETURN
         DO i = 1, INT(MIN(pair_list%atom_list_size, INT(SIZE(pair_list%atom_list), int_8)))
            IF (pair_list%atom_list(i)%atom1%atom_idx == iatom .AND. &
                pair_list%atom_list(i)%atom2%atom_idx == jatom) THEN
               find_atom_pair = i
               RETURN
            END IF
         END DO

      END FUNCTION find_atom_pair

! **************************************************************************************************
!> 1 if the set pair (iset_l, jset_l) occurs in pair_list%set_list(ilow:ihigh), 0 if not. Takes the whole
!> block rather than its set_list: hfx_libheric_set_pair_type is private in hfx_pair_list_methods, and the
!> bounds index a flat list shared by all atom pairs of the block, so the block is the natural unit.
      INTEGER FUNCTION find_set_pair(pair_list, ilow, ihigh, iset_l, jset_l)

         TYPE(hfx_libheric_atom_pair_list_type), INTENT(IN) :: pair_list
         INTEGER(int_8), INTENT(IN) :: ilow
         INTEGER(int_8), INTENT(IN) :: ihigh
         INTEGER, INTENT(IN) :: iset_l
         INTEGER, INTENT(IN) :: jset_l

         INTEGER(int_8) :: i

         find_set_pair = 0
         DO i = MAX(ilow, 1_int_8), MIN(ihigh, INT(SIZE(pair_list%set_list), int_8))
            IF (pair_list%set_list(i)%set1 == iset_l .AND. pair_list%set_list(i)%set2 == jset_l) THEN
               find_set_pair = INT(i)
               RETURN
            END IF
         END DO

      END FUNCTION find_set_pair

   END SUBROUTINE hfx_libheric_verify_pair_lists

   #:include "hfx_get_pmax_val.fypp"

END MODULE hfx_energy_potential
