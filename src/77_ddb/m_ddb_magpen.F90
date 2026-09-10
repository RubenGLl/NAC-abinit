!{\src2tex{textfont=tt}}
!!****m* ABINIT/m_ddb_magpen
!! NAME
!!  m_ddb_magpen
!!
!! FUNCTION
!!  Convert second- and -third (Berry curvatures) order total energy derivatives
!!  calculated with the magnetic penalty (constrained-B functional) into the
!!  corresponding quantities of different magnetic functionals:
!!  --constrained-M (fixed-spin)
!!  --constrained-H (relaxed spin)
!!  Calculate and write the ensuing clamped-ion susceptibilities. Lattice-mediated
!!  contributions are incorporated in m_ddb_omega_interpol.
!!
!! COPYRIGHT
!!  Copyright (C) 2023 ABINIT group (MR and MS)
!!  This file is distributed under the terms of the
!!  GNU General Public License, see ~abinit/COPYING
!!  or http://www.gnu.org/copyleft/gpl.txt .
!!
!! NOTES
!!
!! PARENTS
!!
!! CHILDREN
!!
!! SOURCE

#if defined HAVE_CONFIG_H
#include "config.h"
#endif

#include "abi_common.h"

module m_ddb_magpen

 use defs_basis
 use m_abicore
 use m_profiling_abi
 use m_errors
 use m_ddb
 use m_fstrings,        only : itoa, sjoin
 use m_macroave,        only : POLINT
 use m_io_tools,        only : open_file
 use m_cgtools,         only : fxphas_seq
 use m_dynmat,          only : pheigvec_normalize
 use m_numeric_tools,   only : polcoe

 implicit none

 public :: ddb_magpen       ! Convert the derivatives calculated with the magnetic penalty into the physically relevant ones.
 public :: local_spinsus    ! Treat local spin susceptibility (2nd-order magnetic derivatives)
 public :: magmom           ! Treat first-order magnetic moments (2nd-order mixed derivatives)
 public :: mp_d2etot        ! Treat 2nd-order nonmagnetic derivatives
 public :: asrw0            ! Apply the ASR correction calculated at w=0 at any value of w
 public :: non_analytic_correction ! Apply the non-analytical correction to the second-order derivatives

 private

! *************************************************************************

contains
!!***

!!****f* m_ddb_magpen/ddb_magpen
!! NAME
!! ddb_magpen
!!
!! FUNCTION
!! Convert the second- and possibly third-order derivatives calculated with the magnetic penalty
!! into physically relevant quantities.
!!
!! INPUTS
!! ddb (INOUT) = ddb block datastructure
!! ddb_lw (INOUT) = ddb_lw block datastructure
!! magpen = amplitude (in Ha) of the applied magnetic penalty
!! mpatpol(2) = Atoms on which the magnetic penalty has been applied
!! mpdir(3) = Directions along which the spin-degrees of freedom have been stiffened
!! mpert = maximum number of ipert
!! mpopt = 1 calculate the frozen-magnetic second-order quantities
!!         2 calculate the spin-relaxed second-order quantities
!! natom= number of atoms in unit cell
!! nph2l= number of directions in the second list of wavevectors
!! ntypat= number of atom types
!! prtopt= 1 print the results, 0 stay silent (internal calls of the omega interpolation)
!! qph2l(3,nph2l)= list of phonon wavevector directions along which the non-analytical
!!                 correction to the second-order derivatives is calculated.
!!                 The directions are in CARTESIAN COORDINATES
!! timdisp= 1 calculate the third-order Berry curvatures
!! ucvol= unit cell volume
!! fs2rs= (optional) if 1, the routine starts from a precalculated ddb%val_fs
!!
!! OUTPUT
!! ddb= ddb%val updated with the corrected second-order derivatives
!!
!! SOURCE

 subroutine ddb_magpen(ddb,ddb_lw,&
& magpen,mpatpol,mpdir,mpert,mpopt,natom,nph2l, &
& prtopt,prtvol,qph2l,rftyp,ucvol,timdisp,xred, &
& fs2rs) !optional

!Arguments -------------------------------
!scalars
 integer,intent(in) :: mpert,mpopt,natom,nph2l,prtopt,prtvol,rftyp,timdisp
 integer,intent(in),optional :: fs2rs
 real(dp),intent(in) :: magpen,ucvol
!arrays
 type(ddb_type),intent(inout) :: ddb,ddb_lw
 integer,intent(in) :: mpatpol(2),mpdir(3)
 real(dp),intent(in) :: qph2l(3,nph2l),xred(3,natom)

!Local variables -------------------------
!scalars
 integer :: iblok,ii,iphl2,jblok,kblok,lblok,nblok,ndim
 integer :: fs2rsMP,nmat,nmdir,optgb
 character(len=500) :: msg
 logical :: qeq0
!arrays
 integer :: rfelfd(4),rfphon(4),rfstrs(4),rfmagn(4),rffreq(4)
 real(dp) :: omega(3),qphnrm(3),qphon(3,3),qpt(3)
 real(dp),allocatable :: val_nac(:,:,:)
 complex(dpc), allocatable :: barmagsus(:,:),invbarmagsus(:,:)
 complex(dpc), allocatable :: invmagsus(:,:), magsus(:,:), invhmat(:,:)
 complex(dpc), allocatable :: barmmom(:,:),barmmom_tr(:,:),mmom(:,:),mmom_tr(:,:)
 complex(dpc), allocatable :: zfield(:,:), zfield_tr(:,:)
 complex(dpc), allocatable :: bc_barmagsus(:,:),bc_ss(:,:),bc_sp(:,:)
 complex(dpc), allocatable :: ifcmat(:,:),ifcmat_fm(:,:),zeff(:,:),zeff_tr(:,:)
 complex(dpc), allocatable :: fmzeff(:,:),fmzeff_tr(:,:)
 complex(dpc), allocatable :: lm_epsilon(:,:),dum_phongreen(:,:)

! *********************************************************************

!If the fixed-spin case has been precalculated, do less stuff
 fs2rsMP=0; if (present(fs2rs)) fs2rsMP=fs2rs

 if (prtopt==1) then
   write(msg, '(2a,(80a),6a)' ) ch10,('=',ii=1,80),ch10,ch10,&
   ' Constrained DFPT section ',ch10,ch10,&
   ' (Quantities are in atomic units and along Cartesian directions)'
   call wrtout([std_out, ab_out], msg)
 end if

 if (magpen<zero) then
   nmat= 1
 else if (magpen>zero) then
   nmat= mpatpol(2) - mpatpol(1) + 1
 end if
 nmdir=sum(mpdir(:))
 ndim=nmat*nmdir
 optgb=1
 ABI_MALLOC(barmagsus,(ndim,ndim))
 ABI_MALLOC(magsus,(ndim,ndim))
 ABI_MALLOC(invbarmagsus,(ndim,ndim))
 ABI_MALLOC(invmagsus,(ndim,ndim))
 ABI_MALLOC(invhmat,(ndim,ndim))
 ABI_MALLOC(barmmom,(ndim,(natom+5)*3))
 ABI_MALLOC(barmmom_tr,((natom+5)*3,ndim))
 ABI_MALLOC(mmom,(ndim,(natom+5)*3))
 ABI_MALLOC(mmom_tr,((natom+5)*3,ndim))
 ABI_MALLOC(zfield,(ndim,(natom+5)*3))
 ABI_MALLOC(zfield_tr,((natom+5)*3,ndim))

 if (.not. allocated(ddb%val_fs)) then
   ABI_MALLOC(ddb%val_fs,(2,ddb%msize,ddb%nblok))
 end if
! if (mpopt==2) ABI_MALLOC(ddb%val_rs,(2,ddb%msize,ddb%nblok))
 if (.not. allocated(ddb%val_rs)) then
   ABI_MALLOC(ddb%val_rs,(2,ddb%msize,ddb%nblok))
 end if

 ABI_MALLOC(ifcmat,(3*natom,3*natom))
 ABI_MALLOC(ifcmat_fm,(3*natom,3*natom))
 ABI_MALLOC(fmzeff,(3,3*natom))
 ABI_MALLOC(fmzeff_tr,(3*natom,3))
 ABI_MALLOC(zeff,(3,3*natom))
 ABI_MALLOC(zeff_tr,(3*natom,3))
 ABI_MALLOC(lm_epsilon,(3,3))
 ABI_MALLOC(dum_phongreen,(3*natom,3*natom))

 !Working copy used to apply the non-analytical correction for each qph2l direction
 !without altering the block baked for the downstream consumers.
 if (nph2l /= 0) then
   ABI_MALLOC(val_nac,(2,ddb%msize,ddb%nblok))
 end if

 nblok=ddb%nblok
 do kblok=1,nblok

   ! Look for the local spin-susceptibility block in the DDB
   omega=zero
   qphon=zero
   qphon(:,1)=ddb%qpt(1:3,kblok)
   qpt=qphon(:,1)
   qeq0=(sqrt(sum(qphon(:,1)**2))<tol8)
   qphnrm(:)=ddb%nrm(1,kblok)
   omega(1)=ddb%omega(1,kblok)
   rfphon(1:2)=0
   rfelfd(1:2)=0
   rfstrs(1:2)=0
   if (magpen<zero) then
     rfmagn(1:2)= 1
   else if (magpen>zero) then
     rfmagn(1:2)= 2
   end if

   if (prtopt==1) then
     write(msg, '(1a,(80a),2a,3f16.8,2a,f16.8,a)' ) ch10,('-',ii=1,80),ch10, &
     ' q point  ', qphon(:,1),ch10,&
     ' frequency', ddb%omega(1,kblok), ch10
     call wrtout([std_out, ab_out], msg)
   end if

   call ddb%get_block(iblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, rftyp, &
  & mpatpol=mpatpol,mpdir=mpdir,omega=omega,rfmagn=rfmagn)

   ! Calculate and write the spin-susceptibility matrices
   if (iblok /= 0) then
     if (prtvol>1 .and. prtopt==1) then
       if (magpen<zero) then
         write(msg, '(2a)' ) ' Spin susceptibility (Uniform Zeeman) ',ch10
         call wrtout([std_out, ab_out], msg)
       else if (magpen>zero) then
         write(msg, '(2a)' ) ' Spin susceptibility (Local Zeeman) ',ch10
         call wrtout([std_out, ab_out], msg)
       end if
     end if

     if (fs2rsMP==1) then
       call local_spinsus(barmagsus,ddb,iblok,invbarmagsus,invmagsus,invhmat,magpen,magsus,&
     & mpatpol,mpdir,mpert,natom,ndim,nmdir,prtopt,prtvol,qpt,xred,fs2rsMP,ddb%val_fs)
     else
       call local_spinsus(barmagsus,ddb,iblok,invbarmagsus,invmagsus,invhmat,magpen,magsus,&
     & mpatpol,mpdir,mpert,natom,ndim,nmdir,prtopt,prtvol,qpt,xred)
     end if

   end if

   ! Calculate and write the induced magnetic moments
   if (prtvol>1 .and. prtopt==1) then
     write(msg, '(2a,(80a),4a)' ) ch10,('-',ii=1,80),ch10,ch10,&
     ' First-order magnetic moments ',ch10
     call wrtout([std_out, ab_out], msg)
   end if

   ! First atomic-displacement
   rfphon(2)=1
   rfelfd(1:2)=0
   rfstrs(1:2)=0
   rfmagn(:)=0
   if (magpen<zero) then
     rfmagn(1)= 1
   else if (magpen>zero) then
     rfmagn(1)= 2
   end if

   call ddb%get_block(iblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, rftyp, &
  & mpatpol=mpatpol,mpdir=mpdir,omega=omega,rfmagn=rfmagn)

   ! Then electric field
   ! Look for the induced magnetic moments block in the DDB
   jblok=0
   if (qeq0) then
     rfphon(2)=0
     rfelfd(2)=2
     rfstrs(1:2)=0
     rfmagn(:)=0
     if (magpen<zero) then
       rfmagn(1)= 1
     else if (magpen>zero) then
       rfmagn(1)= 2
     end if

     call ddb%get_block(jblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, rftyp, &
   & mpatpol=mpatpol,mpdir=mpdir,omega=omega,rfmagn=rfmagn)
   end if

   ! Then macroscopic Zeeman field
   ! Look for the induced magnetic moments block in the DDB
   lblok=0
   rfphon(:)=0
   rfelfd(:)=0
   rfstrs(1:2)=0
   rfmagn(2)=1
   if (magpen<zero) then
     rfmagn(1)= 1
   else if (magpen>zero) then
     rfmagn(1)= 2
   end if

   call ddb%get_block(lblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, rftyp, &
 & mpatpol=mpatpol,mpdir=mpdir,omega=omega,rfmagn=rfmagn)

   if (iblok /= 0 .or. jblok /=0 .or. lblok/=0) then
     if (fs2rsMP==1) then
       call magmom(barmmom,barmmom_tr,ddb,invbarmagsus,invhmat,iblok,jblok,lblok,magpen,magsus,mmom,mmom_tr,&
     & mpatpol,mpdir,mpert,natom,ndim,nmdir,prtopt,prtvol,qpt,xred,zfield,zfield_tr,fs2rsMP,ddb%val_fs)
     else
       call magmom(barmmom,barmmom_tr,ddb,invbarmagsus,invhmat,iblok,jblok,lblok,magpen,magsus,mmom,mmom_tr,&
     & mpatpol,mpdir,mpert,natom,ndim,nmdir,prtopt,prtvol,qpt,xred,zfield,zfield_tr)
     end if
   end if

   !Now calculate the non-magnetic second-order quantities
   if (prtopt==1) then
     write(msg, '(2a,(80a),4a)' ) ch10,('-',ii=1,80),ch10,ch10,&
     ' Second-order linear-response tensors ',ch10
     call wrtout([std_out, ab_out], msg)
   end if

   !Convert ddb%val to second-order energies
   call ddb%to_d2etot(ddb%val,kblok,0,qeq0,qphon,qphnrm,ucvol,optgb,omega=omega)

   !On the second call to ddb_magpen (nph2l/=0 and mpopt=2) ddb%val_fs has also
   !to be transformed into second-order energies.
   if (fs2rsMP==1) then
     call ddb%to_d2etot(ddb%val_fs,kblok,0,qeq0,qphon,qphnrm,ucvol,optgb,omega=omega)
   end if

   !Convert second-order derivatives to diferent magnetic boundary conditions
   if (fs2rsMP==1) then
     call mp_d2etot(barmagsus,ddb,kblok,magsus,mpert,mpopt,natom, &
   & ndim,zfield,zfield_tr,fs2rsMP,ddb%val_fs,ddb%val_rs)
   else
     call mp_d2etot(barmagsus,ddb,kblok,magsus,mpert,mpopt,natom, &
   & ndim,zfield,zfield_tr)
   end if

   !Convert second-order energies to the physical quantities of ddb%val
   call ddb%to_d2etot(ddb%val,kblok,1,qeq0,qphon,qphnrm,ucvol,optgb,omega=omega)
   call ddb%to_d2etot(ddb%val_fs,kblok,1,qeq0,qphon,qphnrm,ucvol,optgb,omega=omega)
   if (mpopt==2) call ddb%to_d2etot(ddb%val_rs,kblok,1,qeq0,qphon,qphnrm,ucvol,optgb,omega=omega)

   !Print the physical quantities in the new magnetic boundary conditions,
   !adding the non-analytical correction when a second list of directions is given.
   if (nph2l /= 0) then
     !CAUTION: the non-analytical correction is applied to the fixed-spin
     !quantities. It is direction-dependent, so the fixed-spin matrix is
     !printed for every direction of the qph2l list (each one built on a
     !pristine copy val_nac). The first direction is then baked into
     !ddb%val_fs for the downstream consumers (omega interpolation, ddb%val,
     !and the correction removal performed later in anaddb).
     if (prtopt==1 .and. mpopt==1) then
       do iphl2= 1, nph2l
         val_nac(:,:,:)= ddb%val_fs(:,:,:)
         call non_analytic_correction(iblok,mpatpol,mpdir,mpert,&
       & natom,ndim,nmdir,1,qph2l(:,iphl2),ucvol,val_nac)
         write(msg, '(2a,3f16.8,a)' ) ch10,&
       & ' Non-analytical correction along the direction q = ',qph2l(:,iphl2),ch10
         call wrtout([std_out, ab_out], msg)
         call mp_d2etot_print(ddb,val_nac,kblok,mpert,natom,nblok,1,omega,qeq0,qphnrm,qphon,ddb%msize)
       end do
     end if

     !Bake the first direction into ddb%val_fs for the downstream consumers.
     call non_analytic_correction(iblok,mpatpol,mpdir,mpert,&
   & natom,ndim,nmdir,1,qph2l(:,1),ucvol,ddb%val_fs)

     !The relaxed-spin matrix keeps its (recomputed) treatment, printed as is.
     if (prtopt==1 .and. mpopt==2) then
       call mp_d2etot_print(ddb,ddb%val_rs,kblok,mpert,natom,nblok,2,omega,qeq0,qphnrm,qphon,ddb%msize)
     end if
   else
     !No second list of directions: print the analytic (uncorrected) tensors.
     if (prtopt==1) then
       if (mpopt==1) then
         call mp_d2etot_print(ddb,ddb%val_fs,kblok,mpert,natom,nblok,1,omega,qeq0,qphnrm,qphon,ddb%msize)
       else if (mpopt==2) then
         call mp_d2etot_print(ddb,ddb%val_rs,kblok,mpert,natom,nblok,2,omega,qeq0,qphnrm,qphon,ddb%msize)
       end if
     end if
   end if

   rfmagn(:)=0
   rfelfd(:)=0
   rfphon(:)=0

 end do

 ! BERRY CURVATURES
 if (timdisp==1) then

   ABI_MALLOC(ddb_lw%val_fs,(2,ddb_lw%msize,ddb_lw%nblok))

   ABI_MALLOC(bc_barmagsus,(ndim,ndim))
   ABI_MALLOC(bc_ss,(ndim,ndim))
   ABI_MALLOC(bc_sp,(ndim,(natom+5)*3))

   write(msg, '(2a,(80a),4a)' ) ch10,('=',ii=1,80),ch10,ch10,&
   ' Frequency-derivatives (Berry curvatures) constrained DFPT section ',ch10
   call wrtout([std_out, ab_out], msg)

   rffreq(:)=0
   nblok=ddb_lw%nblok
   do kblok=1,nblok

     if (ddb_lw%typ(kblok)/=33) cycle

     !Berry curvature of the penalized spin-susceptibility
     qphon=zero
     qphon(:,1)=ddb_lw%qpt(1:3,kblok)
     qpt= qphon(:,1)
     qphnrm(:)=ddb_lw%nrm(1,kblok)
     omega(:)=ddb_lw%omega(:,kblok)
     rfphon(1:3)=0
     rfelfd(1:3)=0
     rfstrs(1:3)=0
     rffreq(3)=1
     iblok=0
     if (magpen<zero) then
       rfmagn(1:2)= 1
     else if (magpen>zero) then
       rfmagn(1:2)= 2
     end if

     write(msg, '(a,(80a),a,3(a,3f16.8,a),3(a,f16.8,a))' ) ch10,('-',ii=1,80),ch10, &
     ' q point 1  ', qphon(:,1),ch10,&
     ' q point 2  ', qphon(:,2),ch10,&
     ' q point 3  ', qphon(:,3),ch10,&
     ' frequency 1', ddb_lw%omega(1,kblok), ch10,&
     ' frequency 2', ddb_lw%omega(2,kblok), ch10,&
     ' frequency 3', ddb_lw%omega(3,kblok), ch10
     call wrtout([std_out, ab_out], msg)

     call ddb_lw%get_block(iblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, 33, &
   & mpatpol=mpatpol,mpdir=mpdir,omega=omega,rfmagn=rfmagn,rffreq=rffreq)

     if (iblok /= 0) then
       call berrycurv_ss(bc_barmagsus,bc_ss,ddb_lw,iblok,invbarmagsus,mpatpol,mpdir,mpert,&
     & natom,ndim,nmdir,prtvol,qpt,xred)
     end if

     !Berry curvature of the induced Zeeman fields

     !First atomic-displacement
     iblok=0
     rfphon(2)=1
     rfmagn(:)=0
     if (magpen<zero) then
       rfmagn(1)= 1
     else if (magpen>zero) then
       rfmagn(1)= 2
     end if

     call ddb_lw%get_block(iblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, 33, &
   & mpatpol=mpatpol,mpdir=mpdir,omega=omega,rfmagn=rfmagn,rffreq=rffreq)

     ! Then electric field
     jblok=0
     if (qeq0) then
       rfphon(2)=0
       rfelfd(2)=2

       call ddb_lw%get_block(jblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, 33, &
     & mpatpol=mpatpol,mpdir=mpdir,omega=omega,rfmagn=rfmagn,rffreq=rffreq)
     end if

     ! Then macroscopic Zeeman field
     lblok=0
     if (qeq0) then
       rfelfd(2)=0
       rfmagn(2)=1

       call ddb_lw%get_block(lblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, 33, &
     & mpatpol=mpatpol,mpdir=mpdir,omega=omega,rfmagn=rfmagn,rffreq=rffreq)
     end if

     if (iblok /= 0 .or. jblok /=0 .or. lblok /= 0) then
       call berrycurv_sp(barmmom,bc_sp,bc_ss,ddb_lw,iblok,invbarmagsus,jblok,lblok, &
     & mpatpol,mpdir,mpert,natom,ndim,nmdir,prtvol,qpt,xred)
     end if

     !Berry curvature of other second-order quantites
     call berrycurv_pp(barmagsus,bc_barmagsus,bc_sp,ddb_lw,kblok, &
   & mpert,natom,ndim,qeq0,ucvol,zfield)

     !Print them
     call mp_d3etot_print(ddb_lw,ddb_lw%val_fs,kblok,mpert,natom,nblok,1,omega,&
   & prtvol,qeq0,qphnrm,qphon,ucvol,ddb_lw%msize)

   end do
   ABI_FREE(bc_ss)
   ABI_FREE(bc_sp)
   ABI_FREE(bc_barmagsus)
 end if

!Deallocations
 ABI_FREE(barmagsus)
 ABI_FREE(barmmom)
 ABI_FREE(barmmom_tr)
 ABI_FREE(magsus)
 ABI_FREE(invbarmagsus)
 ABI_FREE(invmagsus)
 ABI_FREE(mmom)
 ABI_FREE(mmom_tr)
 ABI_FREE(zfield)
 ABI_FREE(zfield_tr)
 ABI_FREE(ifcmat)
 ABI_FREE(ifcmat_fm)
 ABI_FREE(zeff)
 ABI_FREE(zeff_tr)
 ABI_FREE(fmzeff)
 ABI_FREE(fmzeff_tr)
 ABI_FREE(lm_epsilon)
 ABI_FREE(dum_phongreen)
 ABI_FREE(invhmat)
 if (nph2l /= 0) then
   ABI_FREE(val_nac)
 end if

 end subroutine ddb_magpen
!!***

!!****f* m_ddb_magpen/local_spinsus
!! NAME
!! local_spinsus
!!
!! FUNCTION
!! Calculate the spin-susceptibility matrix and its inverse
!!
!! INPUTS
!! ddb=  Second-order derivative arrais
!! iblok= index of the current block
!! magpen = amplitude (in Ha) of the applied magnetic penalty
!! mpatpol(2) = Atoms on which the magnetic penalty has been applied
!! mpdir(3) = Directions along which the spin-degrees of freedom have been stiffened
!! mpert =maximum number of ipert
!! natom= number of atoms in unit cell
!! nblok= number of blocks in the DDB
!! nmdir= number of directions along which the magnetic penalty was applied
!! ndim= dimension of the square susceptibilities
!! prtvol= control the volume of information written on output
!! fs2rs= (optional) if 1, the routine starts from a precalculated blkval_fs
!! blkval_fs(2,3,mpert,3,mpert)= fixed-spin 2nd-order derivatives
!! xred(3,natom)= reduced atomic coordinates
!!
!! OUTPUT
!! barmagsus(ndim,ndim)= Penalized spin-sussceptibility tensor
!! invbarmagsus(ndim,ndim)= Inverse of the penalized spin-sussceptibility tensor
!! magsus(ndim,ndim)= Spin-sussceptibility tensor
!! invmagsus(ndim,ndim)= Inverse of spin-sussceptibility tensor
!!
!! SOURCE

 subroutine local_spinsus(barmagsus,ddb,iblok,invbarmagsus,invmagsus,invhmat,magpen,magsus, &
& mpatpol,mpdir,mpert,natom,ndim,nmdir,prtopt,prtvol,qphon,xred, &
& fs2rs,blkval_fs) !optional

!Arguments -------------------------------
!scalars
 integer,intent(in) :: iblok,mpert,natom,ndim,nmdir
 integer,intent(in) :: prtopt,prtvol
 integer,intent(in),optional :: fs2rs
 real(dp),intent(in) :: magpen
!arrays
 type(ddb_type),intent(inout) :: ddb
 integer,intent(in) :: mpatpol(2),mpdir(3)
 real(dp),intent(in),optional :: blkval_fs(2,3,mpert,3,mpert,1)
 real(dp),intent(in) :: qphon(3),xred(3,natom)
 complex(dpc),intent(out) :: barmagsus(ndim,ndim)
 complex(dpc),intent(out) :: invbarmagsus(ndim,ndim)
 complex(dpc),intent(out) :: invhmat(ndim,ndim)
 complex(dpc),intent(out) :: magsus(ndim,ndim)
 complex(dpc),intent(out) :: invmagsus(ndim,ndim)

!Local variables -------------------------
!scalars
 integer :: fs2rs_
 integer :: iat1,iat2,icol,idir1,idir2,index,info,ipert1,ipert2,irow,lwork
 integer :: ipert1_red,ipert2_red,idir1_red,idir2_red
 !real(dp) :: fac
 character(len=1000) :: msg
!arrays
 complex(dpc) :: idty(ndim,ndim)
 integer :: indexat(ndim),indexdir(ndim)
 integer, allocatable :: ipiv(:)
 complex(dpc),allocatable :: work(:),work1(:,:),work2(:,:)
 character(len=1) :: cart(3)=(/'x','y','z'/)

! *********************************************************************

!If fixed-spin case has been precalculated do less stuff
 fs2rs_=0; if (present(fs2rs)) fs2rs_=fs2rs
 if (fs2rs_==1) then
   if (.not.present(blkval_fs)) then
     write(msg, '(3a)' )' No fixed-spin array has been passed to local_spinsus', &
   & ' but fs2rs=1 ',ch10
     ABI_ERROR(msg)
   end if
 end if

!Extract the penalized susceptibility
 idty=(zero,zero)
 ipert2_red= 0
 do iat2= mpatpol(1), mpatpol(2)
   ipert2= natom + 11 + iat2
   ipert2_red= ipert2_red + 1
   idir2_red= 0
   do idir2= 1, 3
     if (mpdir(idir2)==0) cycle
     idir2_red= idir2_red + 1
     icol=idir2_red+(ipert2_red-1)*nmdir
     indexat(icol)=iat2
     indexdir(icol)=idir2
     idty(icol,icol)=(one,zero)
     ipert1_red=0
     do iat1= mpatpol(1), mpatpol(2)
       ipert1= natom + 11 + iat1
       ipert1_red= ipert1_red + 1
       idir1_red= 0
       do idir1= 1, 3
         if (mpdir(idir1)==0) cycle
         idir1_red=idir1_red+1
         irow=idir1_red+(ipert1_red-1)*nmdir
         index= idir1 + 3*((ipert1-1)+mpert*((idir2-1)+3*(ipert2-1)))

         !Apply a phase factor to adopt the same Gonze&Lee convention as for atomic
         !displacements at finite q (See M. Stengel PRB 2013).
         if (fs2rs_==0) then
           barmagsus(irow,icol)= &
         & cmplx(ddb%val(1,index,iblok),ddb%val(2,index,iblok),kind=dpc) &
         & * exp(two_pi*(0.d0,1.d0)*dot_product(qphon,xred(:,iat1)-xred(:,iat2)))
         else if (fs2rs_==1) then
           invmagsus(irow,icol)= &
         & cmplx(blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok), &
         & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),kind=dpc)
         end if

       end do
     end do
   end do
 end do

!Use magsus to store the intermediate array
 magsus=idty-magpen*barmagsus

!Invert the arrays
 ABI_MALLOC(work1,(ndim,ndim))
 ABI_MALLOC(work2,(ndim,ndim))
 if (fs2rs_==0) then
   work1=barmagsus
 else if (fs2rs_==1) then
   work1=invmagsus
 end if
 work2=magsus

 ABI_MALLOC(ipiv,(ndim))
 call zgetrf( ndim, ndim, work1, ndim, ipiv, info )
 ABI_CHECK(info == 0, sjoin('zgetrf returned:', itoa(info)))

 ABI_MALLOC(work,(2))
 call zgetri( ndim, work1, ndim, ipiv, work, -1, info )
 ABI_CHECK(info == 0, sjoin('zgetri returned:', itoa(info)))
 lwork=int(work(1))

 ABI_REMALLOC(work,(lwork))
 call zgetri( ndim, work1, ndim, ipiv, work, lwork, info )
 ABI_CHECK(info == 0, sjoin('zgetri returned:', itoa(info)))

 if (fs2rs_==1) then !Not entered on the first call to ddb_magpen. Only on the
                     !second one and on the omega interpolation.
   magsus=work1
   ABI_SFREE(ipiv)
   ABI_SFREE(work1)
   ABI_SFREE(work2)
   ABI_SFREE(work)
   !The internal call from m_ddb_omega (prtopt==0) wants no printing at all.
   if (prtopt==0) return
 end if

 if (fs2rs_==0) then !Not wanted on the second call to ddb_magpen in anaddb.F90

 call zgetrf( ndim, ndim, work2, ndim, ipiv, info )
 ABI_CHECK(info == 0, sjoin('zgetrf returned:', itoa(info)))

 call zgetri( ndim, work2, ndim, ipiv, work, -1, info )
 ABI_CHECK(info == 0, sjoin('zgetri returned:', itoa(info)))
 lwork=int(work(1))

 ABI_REMALLOC(work,(lwork))
 call zgetri( ndim, work2, ndim, ipiv, work, lwork, info )
 ABI_CHECK(info == 0, sjoin('zgetri returned:', itoa(info)))
 ABI_FREE(work)

 !Write the results in meaningfull arrays
 invbarmagsus=work1

 !At last, calculate the susceptibility and its inverse
 invhmat=work2
 magsus=matmul(work2,barmagsus)
 invmagsus=invbarmagsus-magpen*idty

 ABI_FREE(ipiv)
 ABI_FREE(work1)
 ABI_FREE(work2)

 !RG: TMP shift of invmagsus for CrSBr (Bulk or Monolayer)
 ! do irow= 1, ndim
 !    invmagsus(irow,irow)= invmagsus(irow,irow) - 2.072d-4
 ! end do
 ! invmagsus(1,3)= invmagsus(1,3) + 1.924d-4
 ! invmagsus(2,4)= invmagsus(2,4) + 1.924d-4
 ! invmagsus(3,1)= invmagsus(3,1) + 1.924d-4
 ! ! invmagsus(4,2)= invmagsus(4,2) + 1.924d-4
 ! do irow= 1, ndim
 !    invmagsus(irow,irow)= invmagsus(irow,irow) - 1.59692585d-4
 ! end do
 ! invmagsus(1,3)= invmagsus(1,3) + 1.5920267927d-4
 ! invmagsus(2,4)= invmagsus(2,4) + 1.5920267927d-4
 ! invmagsus(5,7)= invmagsus(5,7) + 1.5920267927d-4
 ! invmagsus(6,8)= invmagsus(6,8) + 1.5920267927d-4
 ! invmagsus(7,5)= invmagsus(7,5) + 1.5920267927d-4
 ! invmagsus(8,6)= invmagsus(8,6) + 1.5920267927d-4
 ! invmagsus(3,1)= invmagsus(3,1) + 1.5920267927d-4
 ! invmagsus(4,2)= invmagsus(4,2) + 1.5920267927d-4
 ! do irow= 1, ndim
 !    invmagsus(irow,irow)= invmagsus(irow,irow) - 1.957567944d-4
 ! end do
 ! invmagsus(1,3)= invmagsus(1,3) + 1.9515624d-4
 ! invmagsus(2,4)= invmagsus(2,4) + 1.9515624d-4
 ! invmagsus(5,7)= invmagsus(5,7) + 1.9515624d-4
 ! invmagsus(6,8)= invmagsus(6,8) + 1.9515624d-4
 ! invmagsus(7,5)= invmagsus(7,5) + 1.9515624d-4
 ! invmagsus(8,6)= invmagsus(8,6) + 1.9515624d-4
 ! invmagsus(3,1)= invmagsus(3,1) + 1.9515624d-4
 ! invmagsus(4,2)= invmagsus(4,2) + 1.9515624d-4

 end if !fs2rs_==0

 if (prtopt==1.and.prtvol>1) then

   !Write results in output
   if (magpen > zero) then
     call wrtout([ab_out,std_out], ' Local spin susceptibility ')
     call wrtout([ab_out,std_out], '  atom1  dir  atom2  dir        Real              Imag')
     do irow=1, ndim
       do icol=1, ndim
         write(msg,'(2(i4,4x,a2,2x),2x,2es18.9)' ) &
       & indexat(irow), cart(indexdir(irow)), indexat(icol), cart(indexdir(icol)), &
       & real(magsus(irow,icol)), aimag(magsus(irow,icol))
         call wrtout([ab_out,std_out], msg)
       end do
     end do
     call wrtout([ab_out,std_out], '   ')

     call wrtout([ab_out,std_out], ' Inverse of local spin susceptibility ')
     call wrtout([ab_out,std_out], '  atom1  dir  atom2  dir        Real              Imag')
     do irow=1, ndim
       do icol=1, ndim
         write(msg,'(2(i4,4x,a2,2x),2x,2es18.9)' ) &
       & indexat(irow), cart(indexdir(irow)), indexat(icol), cart(indexdir(icol)), &
       & real(invmagsus(irow,icol)), aimag(invmagsus(irow,icol))
         call wrtout([ab_out,std_out], msg)
       end do
     end do
     call wrtout([ab_out,std_out], '   ')

     if (prtvol > 2) then
       call wrtout([ab_out,std_out], ' Penalized local spin susceptibility ')
       call wrtout([ab_out,std_out], '  atom1  dir  atom2  dir        Real              Imag')
       do irow=1, ndim
         do icol=1, ndim
           write(msg,'(2(i4,4x,a2,2x),2x,2es18.9)' ) &
         & indexat(irow), cart(indexdir(irow)), indexat(icol), cart(indexdir(icol)), &
         & real(barmagsus(irow,icol)), aimag(barmagsus(irow,icol))
           call wrtout([ab_out,std_out], msg)
         end do
       end do
       call wrtout([ab_out,std_out], '   ')

       call wrtout([ab_out,std_out], ' Inverse of penalized local spin susceptibility ')
       call wrtout([ab_out,std_out], '  atom1  dir  atom2  dir        Real              Imag')
       do irow=1, ndim
         do icol=1, ndim
           write(msg,'(2(i4,4x,a2,2x),2x,2es18.9)' ) &
         & indexat(irow), cart(indexdir(irow)), indexat(icol), cart(indexdir(icol)), &
         & real(invbarmagsus(irow,icol)), aimag(invbarmagsus(irow,icol))
           call wrtout([ab_out,std_out], msg)
         end do
       end do
       call wrtout([ab_out,std_out], '   ')

       call wrtout([ab_out,std_out], ' Inverse of H matrix (I-alpha barchi)^{-1} ')
       call wrtout([ab_out,std_out], '  atom1  dir  atom2  dir        Real              Imag')
       do irow=1, ndim
         do icol=1, ndim
           write(msg,'(2(i4,4x,a2,2x),2x,2es18.9)' ) &
         & indexat(irow), cart(indexdir(irow)), indexat(icol), cart(indexdir(icol)), &
         & real(invhmat(irow,icol)), aimag(invhmat(irow,icol))
           call wrtout([ab_out,std_out], msg)
         end do
       end do
       call wrtout([ab_out,std_out], '   ')
     end if

   end if !magpen>zero

 end if !prtopt

!Store the FS and RS flavors on the DDB array
 ipert2_red= 0
 do iat2= mpatpol(1), mpatpol(2)
   ipert2= natom + 11 + iat2
   ipert2_red= ipert2_red + 1
   idir2_red= 0
   do idir2= 1, 3
     if (mpdir(idir2)==0) cycle
     idir2_red= idir2_red + 1
     icol=idir2_red+(ipert2_red-1)*nmdir
     ipert1_red=0
     do iat1= mpatpol(1), mpatpol(2)
       ipert1= natom + 11 + iat1
       ipert1_red= ipert1_red + 1
       idir1_red= 0
       do idir1= 1, 3
         if (mpdir(idir1)==0) cycle
         idir1_red=idir1_red+1
         irow=idir1_red+(ipert1_red-1)*nmdir
         index= idir1 + 3*((ipert1-1)+mpert*((idir2-1)+3*(ipert2-1)))

         ddb%val_fs(1,index,iblok)=real(invmagsus(irow,icol))
         ddb%val_fs(2,index,iblok)=aimag(invmagsus(irow,icol))

         ddb%val_rs(1,index,iblok)=real(magsus(irow,icol))
         ddb%val_rs(2,index,iblok)=aimag(magsus(irow,icol))

       end do
     end do
   end do
 end do

 end subroutine local_spinsus
!!***

!!****f* m_ddb_magpen/magmom
!! NAME
!! magmom
!!
!! FUNCTION
!! Calculate the first-order magnetic moments and the constrained
!! Zeeman fields
!!
!! INPUTS
!! ddb=  Second-order derivative arrais
!! invbarmagsus(ndim,ndim)= Inverse of the penalized spin-sussceptibility tensor
!! iblok= index of the atomic displacement block
!! jblok= index of the electric field block
!! magsus(ndim,ndim)= Spin-sussceptibility tensor
!! magpen = amplitude (in Ha) of the applied magnetic penalty
!! mpatpol(2) = Atoms on which the magnetic penalty has been applied
!! mpdir(3) = Directions along which the spin-degrees of freedom have been stiffened
!! mpert =maximum number of ipert
!! natom= number of atoms in unit cell
!! nblok= number of blocks in the DDB
!! nmdir= number of directions along which the magnetic penalty was applied
!! ndim= dimension of the square susceptibilities
!! prtvol= control the volume of information written on output
!! fs2rs= (optional) if 1, the routine starts from a precalculated blkval_fs
!! blkval_fs(2,3,mpert,3,mpert)= fixed-spin 2nd-order derivatives
!!
!! OUTPUT
!! barmmom(ndim,(natom+2)*3)= penalized first order magnetic moments on the atoms and
!!  directions of the penalty induced by atomic displacements and/or electric fields.
!! mmom(ndim,(natom+2)*3)= first order magnetic moments on the atoms and
!!  directions of the penalty induced by atomic displacements and/or electric fields.
!! zfield(ndim,(natom+2)*3)= Zeeman fields at constrained magnetic moments.
!!
!! SOURCE

 subroutine magmom(barmmom,barmmom_tr,ddb,invbarmagsus,invhmat,iblok,jblok,lblok,magpen,magsus,mmom,mmom_tr,&
& mpatpol,mpdir,mpert,natom,ndim,nmdir,prtopt,prtvol,qphon,xred,zfield,zfield_tr, &
& fs2rs,blkval_fs) !optional

!Arguments -------------------------------
!scalars
 integer,intent(in) :: iblok,jblok,lblok,mpert,natom,ndim,nmdir,prtopt,prtvol
 integer,intent(in),optional :: fs2rs
 real(dp),intent(in) :: magpen
!arrays
 type(ddb_type),intent(inout) :: ddb
 real(dp),intent(in) :: qphon(3),xred(3,natom)
 integer,intent(in) :: mpatpol(2),mpdir(3)
 real(dp),intent(in),optional :: blkval_fs(2,3,mpert,3,mpert,1)
 complex(dpc),intent(out) :: barmmom(ndim,(natom+5)*3)
 complex(dpc),intent(out) :: barmmom_tr((natom+5)*3,ndim)
 complex(dpc),intent(in) :: invbarmagsus(ndim,ndim)
 complex(dpc),intent(in) :: invhmat(ndim,ndim)
 complex(dpc),intent(in) :: magsus(ndim,ndim)
 complex(dpc),intent(out) :: mmom(ndim,(natom+5)*3)
 complex(dpc),intent(out) :: mmom_tr((natom+5)*3,ndim)
 complex(dpc),intent(out) :: zfield(ndim,(natom+5)*3)
 complex(dpc),intent(out) :: zfield_tr((natom+5)*3,ndim)
!Local variables -------------------------
!scalars
 integer :: fs2rs_
 integer :: iat1,icol,idir1,idir2,index,ipert1,ipert2,irow
 integer :: ipert1_red,idir1_red,jndex,zblok
 complex(dpc) :: qfac, qfac_tr
 character(len=1000) :: msg
!arrays
 integer :: indexat1(ndim),indexdir1(ndim)
 integer :: indexat2((natom+5)*3),indexdir2((natom+5)*3)
 complex(dpc) :: mmom_alt(ndim,(natom+5)*3)
 character(len=1) :: cart(3)=(/'x','y','z'/)

! *********************************************************************

!If fixed-spin case has been precalculated do less stuff
 fs2rs_=0; if (present(fs2rs)) fs2rs_=fs2rs
 if (fs2rs_==1) then
   if (.not.present(blkval_fs)) then
     write(msg, '(3a)' )' No fixed-spin array has been passed to magmom', &
   & ' but fs2rs=1 ',ch10
     ABI_ERROR(msg)
   end if
 end if

!Extract the penalized moments
 do ipert2=1,natom+5
   !exclude strain perturbation
   if (ipert2==natom+3.or.ipert2==natom+4) cycle
   do idir2=1,3
     icol=idir2+(ipert2-1)*3
     indexat2(icol)=ipert2
     indexdir2(icol)=idir2

     ipert1_red= 0
     do iat1= mpatpol(1), mpatpol(2)
       ipert1= natom + 11 + iat1
       ipert1_red= ipert1_red + 1
       idir1_red= 0

       !Apply a phase factor to adopt the same Gonze&Lee convention as for atomic
       !displacements at finite q (See M. Stengel PRB 2013).
       qfac= exp(two_pi*(0.d0,1.d0)* dot_product(qphon,xred(:,iat1)))
       qfac_tr= exp(-two_pi*(0.d0,1.d0)* dot_product(qphon,xred(:,iat1)))
       do idir1= 1, 3
         if (mpdir(idir1)==0) cycle
         idir1_red= idir1_red + 1
         irow=idir1_red+(ipert1_red-1)*nmdir
         indexat1(irow)=iat1
         indexdir1(irow)=idir1
         index= idir1 + 3*((ipert1-1)+mpert*((idir2-1)+3*(ipert2-1)))
         jndex= idir2 + 3*((ipert2-1)+mpert*((idir1-1)+3*(ipert1-1)))

         if (fs2rs_==0) then
           if (iblok /=0 .and. ipert2 <= natom) then
             barmmom(irow,icol)= cmplx(ddb%val(1,index,iblok),ddb%val(2,index,iblok),kind=dpc) * qfac
             barmmom_tr(icol,irow)= cmplx(ddb%val(1,jndex,iblok),ddb%val(2,jndex,iblok),kind=dpc) * qfac_tr
           else if (jblok /=0 .and. ipert2 == natom+2) then
             barmmom(irow,icol)= cmplx(ddb%val(1,index,jblok),ddb%val(2,index,jblok),kind=dpc)
             barmmom_tr(icol,irow)= cmplx(ddb%val(1,jndex,jblok),ddb%val(2,jndex,jblok),kind=dpc)
           else if (lblok /=0 .and. ipert2 == natom+5) then
             barmmom(irow,icol)= cmplx(ddb%val(1,index,lblok),ddb%val(2,index,lblok),kind=dpc) * qfac
             barmmom_tr(icol,irow)= cmplx(ddb%val(1,jndex,lblok),ddb%val(2,jndex,lblok),kind=dpc) * qfac_tr
           end if
         else if (fs2rs_==1) then
           zfield(irow,icol)= &
         & cmplx(blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok), &
         & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),kind=dpc)
           zfield_tr(icol,irow)= &
         & cmplx(blkval_fs(1,idir2,ipert2,idir1,ipert1,iblok), &
         & blkval_fs(2,idir2,ipert2,idir1,ipert1,iblok),kind=dpc)
         end if

       end do
     end do
   end do
 end do

!Compute the Zeeman fields
 if (fs2rs_==0) then
   zfield=-matmul(invbarmagsus,barmmom)
   zfield_tr=-matmul(barmmom_tr,invbarmagsus)
 end if

!Compute the moments
 if (fs2rs_==0) then
   mmom=-matmul(magsus,zfield)
   mmom_alt=matmul(invhmat,barmmom)
   mmom_tr=matmul(barmmom_tr,invhmat)
 else if (fs2rs_==1) then
   mmom=-matmul(magsus,zfield)
   mmom_alt=mmom !RG: TMP? COMPARE WITH OFFICIAL VERSION
   mmom_tr=-matmul(zfield_tr,magsus)
   ! RG: The internal call from m_ddb_omega (prtopt==0) wants no printing at all.
   if (prtopt==0) return
 end if

 if (prtopt==1.and.prtvol>1) then

  !Write the results
   if (magpen > zero) then

     !Atomic displacements
     if (iblok /= 0) then
       call wrtout([ab_out,std_out], ' Local Zeeman fields induced by atomic displacements (at constrained magnetic moments)')
       call wrtout([ab_out,std_out], '  atom1  dir  atom2  dir        Real              Imag')
       do irow=1, ndim
         do icol=1, natom*3
           write(msg,'(2(i4,4x,a2,2x),2x,2es18.9)' ) &
         & indexat1(irow), cart(indexdir1(irow)), indexat2(icol), cart(indexdir2(icol)), &
         & real(zfield(irow,icol)), aimag(zfield(irow,icol))
           call wrtout([ab_out,std_out], msg)
         end do
       end do
       call wrtout([ab_out,std_out], '   ')

       call wrtout([ab_out,std_out], ' Local magnetic moments induced by atomic displacements (from induced Zeeman fields)')
       call wrtout([ab_out,std_out], '  atom1  dir  atom2  dir        Real              Imag')
       do irow=1, ndim
         do icol=1, natom*3
           write(msg,'(2(i4,4x,a2,2x),2x,2es18.9)' ) &
         & indexat1(irow), cart(indexdir1(irow)), indexat2(icol), cart(indexdir2(icol)), &
         & real(mmom(irow,icol)), aimag(mmom(irow,icol))
           call wrtout([ab_out,std_out], msg)
         end do
       end do
       call wrtout([ab_out,std_out], '   ')

       call wrtout([ab_out,std_out], ' Local magnetic moments induced by atomic displacements (from induced penalized moments)')
       call wrtout([ab_out,std_out], '  atom1  dir  atom2  dir        Real              Imag')
       do irow=1, ndim
         do icol=1, natom*3
           write(msg,'(2(i4,4x,a2,2x),2x,2es18.9)' ) &
         & indexat1(irow), cart(indexdir1(irow)), indexat2(icol), cart(indexdir2(icol)), &
         & real(mmom_alt(irow,icol)), aimag(mmom_alt(irow,icol))
           call wrtout([ab_out,std_out], msg)
         end do
       end do
       call wrtout([ab_out,std_out], '   ')
     end if

     !Electric field
     if (jblok /= 0) then
       call wrtout([ab_out,std_out], ' Local Zeeman fields induced by electric field (at constrained magnetic moments)')
       call wrtout([ab_out,std_out], '  atom1  dir  E-dir            Real              Imag')
       do irow=1, ndim
         do icol=(natom+1)*3+1, (natom+2)*3
           write(msg,'(i4,4x,a2,4x,a2,6x,2es18.9)' ) &
         & indexat1(irow), cart(indexdir1(irow)), cart(indexdir2(icol)), &
         & real(zfield(irow,icol)), aimag(zfield(irow,icol))
           call wrtout([ab_out,std_out], msg)
         end do
       end do
       call wrtout([ab_out,std_out], '   ')
       call wrtout([ab_out,std_out], ' Local magnetic moments induced by electric field (from induced Zeeman fields)')
       call wrtout([ab_out,std_out], '  atom1  dir  E-dir            Real              Imag')
       do irow=1, ndim
         do icol=(natom+1)*3+1, (natom+2)*3
           write(msg,'(i4,4x,a2,4x,a2,6x,2es18.9)' ) &
         & indexat1(irow), cart(indexdir1(irow)), cart(indexdir2(icol)), &
         & real(mmom(irow,icol)), aimag(mmom(irow,icol))
           call wrtout([ab_out,std_out], msg)
         end do
       end do
       call wrtout([ab_out,std_out], '   ')
       call wrtout([ab_out,std_out], ' Local magnetic moments induced by electric field (from induced penalized moments)')
       call wrtout([ab_out,std_out], '  atom1  dir  E-dir            Real              Imag')
       do irow=1, ndim
         do icol=(natom+1)*3+1, (natom+2)*3
           write(msg,'(i4,4x,a2,4x,a2,6x,2es18.9)' ) &
         & indexat1(irow), cart(indexdir1(irow)), cart(indexdir2(icol)), &
         & real(mmom_alt(irow,icol)), aimag(mmom_alt(irow,icol))
           call wrtout([ab_out,std_out], msg)
         end do
       end do
       call wrtout([ab_out,std_out], '   ')
     end if

     !Macroscopic Zeeman
     if (lblok /= 0) then
       call wrtout([ab_out,std_out], ' Local Zeeman fields induced by macroscopic Zeeman field (at constrained magnetic moments)')
       call wrtout([ab_out,std_out], '  atom1  dir  B-dir            Real              Imag')
       do irow=1, ndim
         do icol=(natom+4)*3+1, (natom+5)*3
           write(msg,'(i4,4x,a2,4x,a2,6x,2es18.9)' ) &
         & indexat1(irow), cart(indexdir1(irow)), cart(indexdir2(icol)), &
         & real(zfield(irow,icol)), aimag(zfield(irow,icol))
           call wrtout([ab_out,std_out], msg)
         end do
       end do
       call wrtout([ab_out,std_out], '   ')
       call wrtout([ab_out,std_out], ' Local magnetic moments induced by macroscopic Zeeman field (from induced Zeeman fields)')
       call wrtout([ab_out,std_out], '  atom1  dir  B-dir            Real              Imag')
       do irow=1, ndim
         do icol=(natom+4)*3+1, (natom+5)*3
           write(msg,'(i4,4x,a2,4x,a2,6x,2es18.9)' ) &
         & indexat1(irow), cart(indexdir1(irow)), cart(indexdir2(icol)), &
         & real(mmom(irow,icol)), aimag(mmom(irow,icol))
           call wrtout([ab_out,std_out], msg)
         end do
       end do
       call wrtout([ab_out,std_out], '   ')
       call wrtout([ab_out,std_out], ' Local magnetic moments induced by macroscopic Zeeman field (from induced penalized moments)')
       call wrtout([ab_out,std_out], '  atom1  dir  B-dir            Real              Imag')
       do irow=1, ndim
         do icol=(natom+4)*3+1, (natom+5)*3
           write(msg,'(i4,4x,a2,4x,a2,6x,2es18.9)' ) &
         & indexat1(irow), cart(indexdir1(irow)), cart(indexdir2(icol)), &
         & real(mmom_alt(irow,icol)), aimag(mmom_alt(irow,icol))
           call wrtout([ab_out,std_out], msg)
         end do
       end do
       call wrtout([ab_out,std_out], '   ')
     end if

     if (prtvol > 2) then
       if (iblok /= 0) then
         call wrtout([ab_out,std_out], ' Penalized local magnetic moments induced by atomic displacements ')
         call wrtout([ab_out,std_out], '  atom1  dir  atom2  dir        Real              Imag')
         do irow=1, ndim
           do icol=1, natom*3
             write(msg,'(2(i4,4x,a2,2x),2x,2es18.9)' ) &
           & indexat1(irow), cart(indexdir1(irow)), indexat2(icol), cart(indexdir2(icol)), &
           & real(barmmom(irow,icol)), aimag(barmmom(irow,icol))
             call wrtout([ab_out,std_out], msg)
           end do
         end do
         call wrtout([ab_out,std_out], '   ')
       end if
       if (jblok /= 0) then
         call wrtout([ab_out,std_out], ' Penalized local magnetic moments induced by electric field ')
         call wrtout([ab_out,std_out], '  atom1  dir  E-dir            Real              Imag')
         do irow=1, ndim
           do icol=(natom+1)*3+1, (natom+2)*3
             write(msg,'(i4,4x,a2,4x,a2,6x,2es18.9)' ) &
           & indexat1(irow), cart(indexdir1(irow)), cart(indexdir2(icol)), &
           & real(barmmom(irow,icol)), aimag(barmmom(irow,icol))
             call wrtout([ab_out,std_out], msg)
           end do
         end do
         call wrtout([ab_out,std_out], '   ')
       end if
       if (lblok /= 0) then
         call wrtout([ab_out,std_out], ' Penalized local magnetic moments induced by macroscopic Zeeman field ')
         call wrtout([ab_out,std_out], '  atom1  dir  B-dir            Real              Imag')
         do irow=1, ndim
           do icol=(natom+4)*3+1, (natom+5)*3
             write(msg,'(i4,4x,a2,4x,a2,6x,2es18.9)' ) &
           & indexat1(irow), cart(indexdir1(irow)), cart(indexdir2(icol)), &
           & real(barmmom(irow,icol)), aimag(barmmom(irow,icol))
             call wrtout([ab_out,std_out], msg)
           end do
         end do
         call wrtout([ab_out,std_out], '   ')
       end if
     end if
   end if
 end if

!Store the FS and RS flavors on the DDB array
 do ipert2=1,natom+5
   do idir2=1,3
     icol=idir2+(ipert2-1)*3
     indexat2(icol)=ipert2
     indexdir2(icol)=idir2

     ipert1_red= 0
     do iat1= mpatpol(1), mpatpol(2)
       ipert1= natom + 11 + iat1
       ipert1_red= ipert1_red + 1
       idir1_red= 0
       do idir1= 1, 3
         if (mpdir(idir1)==0) cycle
         idir1_red= idir1_red + 1
         irow=idir1_red+(ipert1_red-1)*nmdir
         indexat1(irow)=iat1
         indexdir1(irow)=idir1
         index= idir1 + 3*((ipert1-1)+mpert*((idir2-1)+3*(ipert2-1)))
         jndex= idir2 + 3*((ipert2-1)+mpert*((idir1-1)+3*(ipert1-1)))

         zblok= 0
         if (iblok /=0 .and. ipert2 <= natom) zblok= iblok
         if (jblok /=0 .and. ipert2 == natom+2) zblok= jblok
         if (lblok /=0 .and. ipert2 == natom+5) zblok= lblok
         if (zblok /= 0) then
           ddb%val_fs(1,index,zblok)=real(zfield(irow,icol))
           ddb%val_fs(2,index,zblok)=aimag(zfield(irow,icol))
           ddb%val_fs(1,jndex,zblok)=real(zfield_tr(icol,irow))
           ddb%val_fs(2,jndex,zblok)=aimag(zfield_tr(icol,irow))

           ddb%val_rs(1,index,zblok)=real(mmom(irow,icol))
           ddb%val_rs(2,index,zblok)=aimag(mmom(irow,icol))
           ddb%val_rs(1,jndex,zblok)=real(mmom_tr(icol,irow))
           ddb%val_rs(2,jndex,zblok)=aimag(mmom_tr(icol,irow))
         end if

       end do
     end do
   end do
 end do

 end subroutine magmom
!!***

!!****f* m_ddb_magpen/mp_d2etot
!! NAME
!! mp_d2etot
!!
!! FUNCTION
!! Calculate the different magnetic flavors (see mpopt below) of the second-
!! order derivatives of total energy
!!
!! INPUTS
!! barmagsus(ndim,ndim)= Penalized spin-sussceptibility tensor (\bar{\chi})
!! (equal to barmom^{\dagger} in the nondissipative regime)
!! ddb= the ddb object
!! iblok= index of the IFCs block
!! invhmat(ndim,ndim)= (I-\alpha\bar{\chi})^-1 matrix
!! magsus(ndim,ndim)= Spin-sussceptibility tensor
!! magpen= magnetic penalty amplitude
!! mpert =maximum number of ipert
!! mpopt = 1 calculate the frozen-spin second-order quantities
!!         2 calculate the relaxed-spin second-order quantities
!! natom= number of atoms in unit cell
!! nblok= number of blocks in the DDB
!! ndim= number of local magnetic degres of freedom
!! qphon= momentum wave-vector
!! xred(3,natom)= reduced atomic coordinates
!! zfield(ndim,(natom+2)*3)= First-order induced Zeeman fields
!! zfield_tr(natom+2)*3,ndim)= Linear-responses to external Zeeman fields
!! (equal to zfield^{\dagger} in the nondissipative regime)
!! fs2rs= (optional) if 1, the routine starts from a precalculated blkval_fs
!! blkval_fs(2,3,mpert,3,mpert,1)= fixed-spin 2nd-order derivatives
!!
!! OUTPUT
!! ddb%val_fs(2,msize,nblok)= second-order derivatives at fixed spin.
!! ddb%val_rs(2,msize,nblok)= second-order derivatives at relaxed spin.
!! blkval_rs(2,3,mpert,3,mpert,1)= (optional) relaxed-spin 2nd-order derivatives
!!
!! SOURCE

 subroutine mp_d2etot(barmagsus,ddb,&
& iblok,magsus,mpert,mpopt,&
& natom,ndim,zfield,zfield_tr,&
& fs2rs,blkval_fs,blkval_rs) !optional

!Arguments -------------------------------
!scalars
 integer,intent(in) :: iblok,mpert,mpopt,natom,ndim
 integer,intent(in),optional :: fs2rs
! real(dp),intent(in) :: magpen
!arrays
 type(ddb_type),intent(inout) :: ddb
 real(dp),intent(in),optional :: blkval_fs(2,3,mpert,3,mpert,1)
 real(dp),intent(out),optional :: blkval_rs(2,3,mpert,3,mpert,1)
 complex(dpc),intent(in) :: barmagsus(ndim,ndim)
! complex(dpc),intent(in) :: invhmat(ndim,ndim)
 complex(dpc),intent(in) :: magsus(ndim,ndim)
 complex(dpc),intent(in) :: zfield(ndim,(natom+5)*3)
 complex(dpc),intent(in) :: zfield_tr((natom+5)*3,ndim)
!Local variables -------------------------
!scalars
 integer :: fs2rs_
 integer :: idir1,idir2,ipert1,ipert2,index,irow,icol
 complex(dpc) :: val_ps,val_fs, val_rs
 character(len=1000) :: msg
!arrays

! *********************************************************************

!If fixed-spin case has been precalculated do less stuff
 fs2rs_=0; if (present(fs2rs)) fs2rs_=fs2rs
 if (fs2rs_==1) then
   if (.not.present(blkval_fs)) then
     write(msg, '(3a)' )' No fixed-spin array has been passed to mp_d2etot', &
   & ' but fs2rs=1 ',ch10
     ABI_ERROR(msg)
   end if
   if (.not.present(blkval_rs)) then
     write(msg, '(3a)' )' No relaxed-spin array has been passed to mp_d2etot', &
   & ' but fs2rs=1 ',ch10
     ABI_ERROR(msg)
   end if
 end if

!Extract the penalized/constrained quantities
 do ipert2= 1, natom+5
   do idir2= 1, 3
     icol= (ipert2-1)*3 + idir2
     do ipert1= 1, natom+5
       do idir1= 1, 3
         irow= (ipert1-1)*3 + idir1
         index= idir1 + 3*((ipert1-1)+mpert*((idir2-1)+3*(ipert2-1)))

         if (fs2rs_==0) then
           !Extract the penalized second-order derivatives
           val_ps= cmplx(ddb%val(1,index,iblok),ddb%val(2,index,iblok),kind=dpc)
           !Calculate the fixed-spin flavor
           val_fs= val_ps + &
         & sum( zfield_tr(irow,:) * matmul( barmagsus,zfield(:,icol) ) )
           ddb%val_fs(1,index,iblok)= real(val_fs)
           ddb%val_fs(2,index,iblok)= aimag(val_fs)
         else if (fs2rs_==1) then
           val_fs= &
         & cmplx(blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok), &
         & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),kind=dpc)
         end if

         if (mpopt==2) then
           !Calculate the relaxed-spin flavor
           val_rs= val_fs - &
         & sum( zfield_tr(irow,:) * matmul( magsus,zfield(:,icol) ) )
           if (fs2rs_==0) then
             ddb%val_rs(1,index,iblok)= real(val_rs)
             ddb%val_rs(2,index,iblok)= aimag(val_rs)
           else if (fs2rs_==1) then
             blkval_rs(1,idir1,ipert1,idir2,ipert2,iblok)=real(val_rs)
             blkval_rs(2,idir1,ipert1,idir2,ipert2,iblok)=aimag(val_rs)
           end if
         end if

       end do
     end do
   end do
 end do

 end subroutine mp_d2etot
!!***

!!****f* m_ddb_magpen/mp_d2etot_print
!! NAME
!! mp_d2etot_print
!!
!! FUNCTION
!! Write on output file the fixed- and relaxed-spin susceptibilities
!!
!! INPUTS
!! blkval= 2nd-order susceptibilities matrix
!! kblok= index of the current block
!! opt= 1 write the frozen-spin second-order quantities
!!      2 write the relaxed-spin second-order quantities
!! omega= frequency of the perturbation
!! qphon= momentum wave-vector
!! ucvol= unit-cell volume
!!
!! OUTPUT
!!
!! SOURCE

 subroutine mp_d2etot_print(ddb,blkval,kblok,mpert,natom,nblok,opt,omega,qeq0,qphnrm,qphon,msize)

!Arguments -------------------------------
!scalars
 class(ddb_type),intent(in) :: ddb
 integer,intent(in) :: kblok,mpert,natom,nblok,opt,msize
 logical,intent(in) :: qeq0
!arrays
 real(dp),intent(in) :: omega(3)
 real(dp),intent(in) :: blkval(2,msize,nblok)
 real(dp),intent(inout) :: qphnrm(3),qphon(3,3)

!Local variables -------------------------
!scalars
 integer :: iblok,idir1,idir2,ipert1,ipert2,irow,icol
 integer :: rftyp,index
 character(len=1000) :: msg
!arrays
 integer :: rfelfd(4),rfmagn(4),rfphon(4),rfstrs(4)
 real(dp) :: val(2)
 character(len=1) :: cart(3)=(/'x','y','z'/)

! *********************************************************************

 rfelfd(:)=0
 rfphon(:)=0
 rfstrs(:)=0
 rfmagn(:)=0
 rftyp = 1

 !IFCs
 rfphon(1:2)=1
 call ddb%get_block(iblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, rftyp, omega=omega)
 if (iblok/=0.and.iblok==kblok) then
   if (opt==1) then
     call wrtout([ab_out,std_out], ' Frozen-spin interatomic force constants')
   else if (opt==2) then
     call wrtout([ab_out,std_out], ' Relaxed-spin interatomic force constants')
   end if
   call wrtout([ab_out,std_out], '  atom1  dir  atom2  dir        Real              Imag')
   do ipert1= 1, natom
     do idir1= 1, 3
       irow=( ipert1-1)*3 + idir1
       do ipert2= 1, natom
         do idir2= 1, 3
           icol=( ipert2-1)*3 + idir2
           index= idir1 + 3*((ipert1-1)+mpert*((idir2-1)+3*(ipert2-1)))
           val(:)=blkval(:,index,kblok)
           write(msg,'(2(i4,4x,a2,2x),2x,2es18.9)') &
         & ipert1, cart(idir1), ipert2, cart(idir2), val(1), val(2)
           call wrtout([ab_out,std_out], msg)
         end do
       end do
       call wrtout([ab_out,std_out], ' ')
     end do
   end do
 end if

 if (qeq0) then

   !Born charges
   rfphon(1:2)=1
   rfelfd(1:2)=2
   call ddb%get_block(iblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, rftyp, omega=omega)
   if (iblok/=0.and.iblok==kblok) then
     if (opt==1) then
       call wrtout([ab_out,std_out], ' Frozen-spin Born effective charges')
     else if (opt==2) then
       call wrtout([ab_out,std_out], ' Relaxed-spin Born effective charges')
     end if
     call wrtout([ab_out,std_out], ' E-dir      atom   dir        Real              Imag')
     ipert1= natom + 2
     do idir1= 1, 3
       do ipert2= 1, natom
         do idir2= 1, 3
           index= idir1 + 3*((ipert1-1)+mpert*((idir2-1)+3*(ipert2-1)))
           val(:)=blkval(:,index,kblok)
           write(msg,'(3x,a2,7x,i3,4x,a2,2x,2es18.9)') &
         & cart(idir1), ipert2, cart(idir2), val(1), val(2)
           call wrtout([ab_out,std_out], msg)
         end do
       end do
       call wrtout([ab_out,std_out], ' ')
     end do
   end if

   !Dielectric tensor
   iblok=0
   rfphon(:)=0
   rfelfd(1:2)=2
   call ddb%get_block(iblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, rftyp, omega=omega)
   if (iblok/=0.and.iblok==kblok) then
     if (opt==1) then
       call wrtout([ab_out,std_out], ' Frozen-spin clamped-ion dielectric tensor')
     else if (opt==2) then
       call wrtout([ab_out,std_out], ' Relaxed-spin clamped-ion dielectric tensor')
     end if
     call wrtout([ab_out,std_out], '  dir  dir        Real              Imag')
     ipert1= ddb%natom + 2
     ipert2= ddb%natom + 2
     do idir2= 1, 3
       do idir1= 1, 3
         index= idir1 + 3*((ipert1-1)+mpert*((idir2-1)+3*(ipert2-1)))
         val(:)=blkval(:,index,kblok)
         write(msg,'(2x,a2,3x,a2,2x,2es18.9)' ) cart(idir1), cart(idir2), &
       & val(1), val(2)
         call wrtout([ab_out,std_out], msg)
       end do
       call wrtout([ab_out,std_out], ' ')
     end do
   end if

   !Magnetoelectric susceptibility
   iblok=0
   rfphon(:)=0
   rfelfd(1)=0
   rfelfd(2)=2
   rfmagn(1)=1
   rfmagn(2)=0
   call ddb%get_block(iblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, rftyp, omega=omega, &
 & rfmagn=rfmagn)
   if (iblok/=0.and.iblok==kblok) then
     if (opt==1) then
       call wrtout([ab_out,std_out], ' Frozen-spin clamped-ion magnetoelectric susceptibility')
     else if (opt==2) then
       call wrtout([ab_out,std_out], ' Relaxed-spin clamped-ion magnetoelectric susceptibility')
     end if
     call wrtout([ab_out,std_out], ' M-dir E-dir        Real              Imag')
     ipert1= ddb%natom + 5
     ipert2= ddb%natom + 2
     do idir2= 1, 3
       do idir1= 1, 3
         index= idir1 + 3*((ipert1-1)+mpert*((idir2-1)+3*(ipert2-1)))
         val(:)=blkval(:,index,kblok)
         write(msg,'(2x,a2,3x,a2,2x,2es18.9)' ) cart(idir1), cart(idir2), &
       & val(1), val(2)
         call wrtout([ab_out,std_out], msg)
       end do
       call wrtout([ab_out,std_out], ' ')
     end do
     call wrtout([ab_out,std_out], ' P-dir H-dir        Real              Imag')
     ipert1= ddb%natom + 2
     ipert2= ddb%natom + 5
     do idir2= 1, 3
       do idir1= 1, 3
         index= idir1 + 3*((ipert1-1)+mpert*((idir2-1)+3*(ipert2-1)))
         val(:)=blkval(:,index,kblok)
         write(msg,'(2x,a2,3x,a2,2x,2es18.9)' ) cart(idir1), cart(idir2), &
       & val(1), val(2)
         call wrtout([ab_out,std_out], msg)
       end do
       call wrtout([ab_out,std_out], ' ')
     end do
   end if

 end if

 !Magnetic susceptibility
 iblok=0
 rfphon(:)=0
 rfelfd(:)=0
 rfmagn(1)=1
 rfmagn(2)=1
 call ddb%get_block(iblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, rftyp, omega=omega, &
& rfmagn=rfmagn)
 if (iblok/=0.and.iblok==kblok) then
   if (opt==1) then
     call wrtout([ab_out,std_out], ' Frozen-spin clamped-ion magnetic susceptibility')
   else if (opt==2) then
     call wrtout([ab_out,std_out], ' Relaxed-spin clamped-ion magnetic susceptibility')
   end if
   call wrtout([ab_out,std_out], '  dir  dir        Real              Imag')
   ipert1= ddb%natom + 5
   ipert2= ddb%natom + 5
   do idir2= 1, 3
     do idir1= 1, 3
       index= idir1 + 3*((ipert1-1)+mpert*((idir2-1)+3*(ipert2-1)))
       val(:)=blkval(:,index,kblok)
       write(msg,'(2x,a2,3x,a2,2x,2es18.9)' ) cart(idir1), cart(idir2), &
     & val(1), val(2)
       call wrtout([ab_out,std_out], msg)
     end do
     call wrtout([ab_out,std_out], ' ')
   end do
 end if

 !Magnetic Born effective charges
 iblok=0
 rfphon(1)=1
 rfelfd(:)=0
 rfmagn(1)=0
 rfmagn(2)=1
 call ddb%get_block(iblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, rftyp, omega=omega, &
& rfmagn=rfmagn)
 if (iblok/=0.and.iblok==kblok) then
   if (opt==1) then
     call wrtout([ab_out,std_out], ' Frozen-spin magnetic Born effective charges')
   else if (opt==2) then
     call wrtout([ab_out,std_out], ' Relaxed-spin magnetic Born effective charges')
   end if
   call wrtout([ab_out,std_out], ' B-dir      atom   dir        Real              Imag')

   ipert1= ddb%natom + 5
   do idir1= 1, 3
     do ipert2= 1, natom
       do idir2= 1, 3
         index= idir1 + 3*((ipert1-1)+mpert*((idir2-1)+3*(ipert2-1)))
         val(:)=blkval(:,index,kblok)
         write(msg,'(3x,a2,7x,i3,4x,a2,2x,2es18.9)') &
       & cart(idir1), ipert2, cart(idir2), val(1), val(2)
         call wrtout([ab_out,std_out], msg)
       end do
     end do
     call wrtout([ab_out,std_out], ' ')
   end do
 end if

 end subroutine mp_d2etot_print
!!***

!!****f* m_ddb_magpen/asrw0
!! NAME
!! asrw0
!!
!! FUNCTION
!! Impose the Acoustic Sum Rule from the w=0 IFCs
!!
!! INPUTS
!! natom= namber of atoms
!! option= if 0, this is the w=0 case, calculate delta_asrw0
!          if 1, use the previously calculated delta_asrw0
!!
!! OUTPUT
!! ifcmat(3*natom,3*natom)= IFC matrix after ASR has been applied.
!! delta_asrw0(3*natom,3)= Amount to remove in order to enforce ASR.
!!
!! SOURCE

 subroutine asrw0(delta_asrw0,ifcmat,natom,option)

!Arguments -------------------------------
!scalars
 integer,intent(in) :: natom,option
!arrays
 real(dp),intent(inout) :: delta_asrw0(3*natom,3)
 complex(dpc),intent(inout) :: ifcmat(3*natom,3*natom)
!Local variables -------------------------
!scalars
 integer :: icol,idir1,idir2,ipert1,ipert2,irow
!arrays

! *********************************************************************

!Calculate the ASR correction
 if (option == 0) then
   delta_asrw0= zero
   do idir1= 1, 3
     do ipert1= 1, natom
       irow= (ipert1-1)*3 + idir1
       do idir2= 1, 3
         do ipert2= 1, natom
           icol= (ipert2-1)*3 + idir2
           delta_asrw0(irow,idir2)=delta_asrw0(irow,idir2) + &
         & real(ifcmat(irow,icol))
         end do
       end do
     end do
   end do
 end if

!Apply the ASR
 do idir1= 1, 3
   do ipert1= 1, natom
     irow= (ipert1-1)*3 + idir1
     do idir2= 1, 3
       icol= (ipert1-1)*3 + idir2
       ifcmat(irow,icol)= ifcmat(irow,icol) - delta_asrw0(irow,idir2)
     end do
   end do
 end do

 end subroutine asrw0
!!***

!!****f* m_ddb_magpen/berrycurv_ss
!! NAME
!! berrycurv_ss
!!
!! FUNCTION
!! Calculate the Berry curvature of the inverse magnetic susceptibility
!! (this is equivalent to the G^(ss) matrix of S.Ren et al.)
!!
!! INPUTS
!! blkval(2,3*mpert*3*mpert*3*mpert,nblok)=  Third-order derivative matrices
!!  In our case, the nblok is restricted to iblok
!! iblok= index of the current block
!! invbarmagsus(ndim,ndim)= Inverse of the penalized spin-sussceptibility tensor
!! mpatpol(2) = Atoms on which the magnetic penalty has been applied
!! mpdir(3) = Directions along which the spin-degrees of freedom have been stiffened
!! mpert =maximum number of ipert
!! natom= number of atoms in unit cell
!! nblok= number of blocks in the DDB
!! nmdir= number of directions along which the magnetic penalty was applied
!! ndim= dimension of the square susceptibilities
!! prtvol= control the volume of information written on output
!!
!! OUTPUT
!! bc_ss(ndim,ndim)= Berry-curvature of the inverse local-spin susceptibility
!!
!! SOURCE

 subroutine berrycurv_ss(bc_barmagsus,bc_ss,ddb_lw,iblok,invbarmagsus,&
& mpatpol,mpdir,mpert,natom,ndim,nmdir,prtvol,qphon,xred)

!Arguments -------------------------------
!scalars
 integer,intent(in) :: iblok,mpert,natom,ndim,nmdir,prtvol
!arrays
 type(ddb_type),intent(inout) :: ddb_lw
 integer,intent(in) :: mpatpol(2),mpdir(3)
 real(dp),intent(in) :: qphon(3),xred(3,natom)
 complex(dpc),intent(in) :: invbarmagsus(ndim,ndim)
 complex(dpc),intent(out) :: bc_ss(ndim,ndim)
 complex(dpc),intent(out) :: bc_barmagsus(ndim,ndim)
!Local variables -------------------------
!scalars
 integer :: iat1,iat2,icol,idir1,idir2,idir3,index
 integer :: ipert1,ipert2,ipert3,irow
 integer :: ipert1_red,ipert2_red,idir1_red,idir2_red
 complex(dpc), parameter :: ione=(0.d0,1.d0)
 character(len=1000) :: msg
!arrays
 complex(dpc) :: idty(ndim,ndim)
 integer :: indexat(ndim),indexdir(ndim)
 character(len=1) :: cart(3)=(/'x','y','z'/)

! *********************************************************************

 !Extract the Berry-curvature of the penalized susceptibility
 idty=(zero,zero)
 ipert3= natom + 9
 idir3= 1
 ipert2_red= 0
 do iat2= mpatpol(1), mpatpol(2)
   ipert2= natom + 11 + iat2
   ipert2_red= ipert2_red + 1
   idir2_red= 0
   do idir2= 1, 3
     if (mpdir(idir2)==0) cycle
     idir2_red= idir2_red + 1
     icol=idir2_red+(ipert2_red-1)*nmdir
     indexat(icol)=iat2
     indexdir(icol)=idir2
     idty(icol,icol)=(one,zero)
     ipert1_red=0
     do iat1= mpatpol(1), mpatpol(2)
       ipert1= natom + 11 + iat1
       ipert1_red= ipert1_red + 1
       idir1_red= 0
       do idir1= 1, 3
         if (mpdir(idir1)==0) cycle
         idir1_red=idir1_red+1
         irow=idir1_red+(ipert1_red-1)*nmdir
         index = idir1 + &
       & 3*((ipert1 - 1) + mpert*((idir2 - 1) + &
       & 3*((ipert2 -1 ) + mpert*((idir3 - 1) + 3*(ipert3 - 1)))))

         !Apply a phase factor to adopt the same Gonze&Lee convention as for atomic
         !displacements at finite q (See M. Stengel PRB 2013).
         bc_barmagsus(irow,icol)= -one* & !To convert from d3etot to local susc.
       & cmplx(ddb_lw%val(1,index,iblok),ddb_lw%val(2,index,iblok),kind=dpc) &
       & * exp(two_pi*(0.d0,1.d0)*dot_product(qphon,xred(:,iat1)-xred(:,iat2)))

       end do
     end do
   end do
 end do

!Calculate the Berry-curvature of the inverse magnetic susceptibility
 bc_ss=-matmul(invbarmagsus,matmul(bc_barmagsus,invbarmagsus))

 if (prtvol>1) then
   call wrtout([ab_out,std_out], ' Fixed-spin Berry curvature of the inverse spin susceptibility ')
   call wrtout([ab_out,std_out], '  atom1  dir  atom2  dir        Real              Imag')
   do irow=1, ndim
     do icol=1, ndim
       write(msg,'(2(i4,4x,a2,2x),2x,2es18.9)' ) &
     & indexat(irow), cart(indexdir(irow)), indexat(icol), cart(indexdir(icol)), &
     & real(bc_ss(irow,icol)), aimag(bc_ss(irow,icol))
       call wrtout([ab_out,std_out], msg)
     end do
   end do
   call wrtout([ab_out,std_out], '   ')
 end if

!Store the FM flavor in the DDB object
 ipert2_red= 0
 do iat2= mpatpol(1), mpatpol(2)
   ipert2= natom + 11 + iat2
   ipert2_red= ipert2_red + 1
   idir2_red= 0
   do idir2= 1, 3
     if (mpdir(idir2)==0) cycle
     idir2_red= idir2_red + 1
     icol=idir2_red+(ipert2_red-1)*nmdir
     ipert1_red=0
     do iat1= mpatpol(1), mpatpol(2)
       ipert1= natom + 11 + iat1
       ipert1_red= ipert1_red + 1
       idir1_red= 0
       do idir1= 1, 3
         if (mpdir(idir1)==0) cycle
         idir1_red=idir1_red+1
         irow=idir1_red+(ipert1_red-1)*nmdir
         index = idir1 + &
       & 3*((ipert1 - 1) + mpert*((idir2 - 1) + &
       & 3*((ipert2 -1 ) + mpert*((idir3 - 1) + 3*(ipert3 - 1)))))

         ddb_lw%val_fs(1,index,iblok)= real(bc_ss(irow,icol))
         ddb_lw%val_fs(2,index,iblok)= aimag(bc_ss(irow,icol))
       end do
     end do
   end do
 end do

 end subroutine berrycurv_ss
!!***

!!****f* m_ddb_magpen/berrycurv_sp
!! NAME
!! berrycurv_sp
!!
!! FUNCTION
!! Calculate the Berry curvature of the spin-phonon Hessian
!! (equivalent to the Berry curvature of the induced Zeeman fields at constrained
!! magnetic moments)
!!
!! INPUTS
!! ddb_lw=  Third-order derivative ddb
!!  In our case, the nblok is restricted to iblok
!! iblok= index of the current block
!! invbarmagsus(ndim,ndim)= Inverse of the penalized spin-sussceptibility tensor
!! mpatpol(2) = Atoms on which the magnetic penalty has been applied
!! mpdir(3) = Directions along which the spin-degrees of freedom have been stiffened
!! mpert =maximum number of ipert
!! natom= number of atoms in unit cell
!! nblok= number of blocks in the DDB
!! nmdir= number of directions along which the magnetic penalty was applied
!! ndim= dimension of the square susceptibilities
!! prtvol= control the volume of information written on output
!!
!! OUTPUT
!!
!! SOURCE

 subroutine berrycurv_sp(barmmom,bc_sp,bc_ss,ddb_lw,iblok,invbarmagsus,&
& jblok,lblok,mpatpol,mpdir,mpert,natom,ndim,nmdir,prtvol,qphon,xred)

!Arguments -------------------------------
!scalars
 integer,intent(in) :: iblok,jblok,lblok,mpert,natom,ndim,nmdir,prtvol
!arrays
 type(ddb_type),intent(inout) :: ddb_lw
 integer,intent(in) :: mpatpol(2),mpdir(3)
 real(dp),intent(in) :: qphon(3),xred(3,natom)
 complex(dpc),intent(in) :: barmmom(ndim,(natom+5)*3)
 complex(dpc),intent(in) :: bc_ss(ndim,ndim)
 complex(dpc),intent(in) :: invbarmagsus(ndim,ndim)
 complex(dpc),intent(out) :: bc_sp(ndim,(natom+5)*3)
!Local variables -------------------------
!scalars
 integer :: iat1,icol,idir1,idir2,idir3,index,ipert1,ipert2,ipert3,irow
 integer :: ipert1_red,idir1_red,jndex
 complex(dpc), parameter :: ione=(0.d0,1.d0)
 complex(dpc) :: qfac
 character(len=1000) :: msg
!arrays
 integer :: indexat1(ndim),indexdir1(ndim)
 integer :: indexat2((natom+5)*3),indexdir2((natom+5)*3)
 complex(dpc) :: bc_barsp(ndim,(natom+5)*3)
! complex(dpc) :: bc_ps((natom+2)*3,ndim)
 character(len=1) :: cart(3)=(/'x','y','z'/)

! *********************************************************************

!Extract the berry curvature of the penalized moments
 bc_barsp=(zero,zero)
 ipert3= natom + 9
 idir3= 1
 do ipert2=1,natom+5
   do idir2=1,3
     icol=idir2+(ipert2-1)*3
     indexat2(icol)=ipert2
     indexdir2(icol)=idir2

     ipert1_red= 0
     do iat1= mpatpol(1), mpatpol(2)
       ipert1= natom + 11 + iat1
       ipert1_red= ipert1_red + 1
       idir1_red= 0

       !Apply a phase factor to adopt the same Gonze&Lee convention as for atomic
       !displacements at finite q (See M. Stengel PRB 2013).
       qfac= exp(two_pi*(0.d0,1.d0)* dot_product(qphon,xred(:,iat1)))
       do idir1= 1, 3
         if (mpdir(idir1)==0) cycle
         idir1_red= idir1_red + 1
         irow=idir1_red+(ipert1_red-1)*nmdir
         indexat1(irow)=iat1
         indexdir1(irow)=idir1
         index = idir1 + &
       & 3*((ipert1 - 1) + mpert*((idir2 - 1) + &
       & 3*((ipert2 -1 ) + mpert*((idir3 - 1) + 3*(ipert3 - 1)))))

         if (iblok /=0 .and. ipert2 <= natom) then
           bc_barsp(irow,icol)= -one* &  !To go from d3etot to induced local field
         & cmplx(ddb_lw%val(1,index,iblok),ddb_lw%val(2,index,iblok),kind=dpc) * qfac
         else if (jblok /=0 .and. ipert2 == natom+2) then
           bc_barsp(irow,icol)= -one* &
         & cmplx(ddb_lw%val(1,index,jblok),ddb_lw%val(2,index,jblok),kind=dpc)
         else if (lblok /=0 .and. ipert2 == natom+5) then
           bc_barsp(irow,icol)= -one* &
         & cmplx(ddb_lw%val(1,index,lblok),ddb_lw%val(2,index,lblok),kind=dpc) * qfac
         end if

       end do
     end do
   end do
 end do

 !Calculate the Berry curvature of the induced Zeeman fields
 bc_sp= -matmul(bc_ss,barmmom) - matmul(invbarmagsus,bc_barsp)

 if (prtvol > 1) then
   if (iblok /= 0) then
     call wrtout([ab_out,std_out], ' Fixed-spin Berry curvature of the Zeeman fields induced by atomic displacements')
     call wrtout([ab_out,std_out], '  atom1  dir  E-dir            Real              Imag')
     do irow=1, ndim
       do icol=1, natom*3
         write(msg,'(2(i4,4x,a2,2x),2x,2es18.9)' ) &
       & indexat1(irow), cart(indexdir1(irow)), indexat2(icol), cart(indexdir2(icol)), &
       & real(bc_sp(irow,icol)), aimag(bc_sp(irow,icol))
         call wrtout([ab_out,std_out], msg)
       end do
     end do
     call wrtout([ab_out,std_out], '   ')
   end if
   if (jblok /= 0) then
     call wrtout([ab_out,std_out], ' Fixed-spin Berry curvature of the Zeeman fields induced by electric field')
     call wrtout([ab_out,std_out], '  atom1  dir  E-dir            Real              Imag')
     do irow=1, ndim
       do icol=(natom+1)*3+1, (natom+2)*3
         write(msg,'(i4,4x,a2,4x,a2,6x,2es18.9)' ) &
       & indexat1(irow), cart(indexdir1(irow)), cart(indexdir2(icol)), &
       & real(bc_sp(irow,icol)), aimag(bc_sp(irow,icol))
         call wrtout([ab_out,std_out], msg)
       end do
     end do
     call wrtout([ab_out,std_out], '   ')
   end if
   if (lblok /= 0) then
     call wrtout([ab_out,std_out], ' Fixed-spin Berry curvature of the Zeeman fields induced by macroscopic Zeeman field')
     call wrtout([ab_out,std_out], '  atom1  dir  B-dir            Real              Imag')
     do irow=1, ndim
       do icol=(natom+4)*3+1, (natom+5)*3
         write(msg,'(i4,4x,a2,4x,a2,6x,2es18.9)' ) &
       & indexat1(irow), cart(indexdir1(irow)), cart(indexdir2(icol)), &
       & real(bc_sp(irow,icol)), aimag(bc_sp(irow,icol))
         call wrtout([ab_out,std_out], msg)
       end do
     end do
     call wrtout([ab_out,std_out], '   ')
   end if
 end if

!Store the FM flavor in the DDB object
 do ipert2=1,natom+5
   do idir2=1,3
     icol=idir2+(ipert2-1)*3
     indexat2(icol)=ipert2
     indexdir2(icol)=idir2

     ipert1_red= 0
     do iat1= mpatpol(1), mpatpol(2)
       ipert1= natom + 11 + iat1
       ipert1_red= ipert1_red + 1
       idir1_red= 0
       do idir1= 1, 3
         if (mpdir(idir1)==0) cycle
         idir1_red= idir1_red + 1
         irow=idir1_red+(ipert1_red-1)*nmdir
         index = idir1 + &
       & 3*((ipert1 - 1) + mpert*((idir2 - 1) + &
       & 3*((ipert2 -1 ) + mpert*((idir3 - 1) + 3*(ipert3 - 1)))))
         jndex = idir2 + &
       & 3*((ipert2 - 1) + mpert*((idir1 - 1) + &
       & 3*((ipert1 -1 ) + mpert*((idir3 - 1) + 3*(ipert3 - 1)))))

         if (iblok /=0 .and. ipert2 <= natom) then
           ddb_lw%val_fs(1,index,iblok)=real(bc_sp(irow,icol))
           ddb_lw%val_fs(2,index,iblok)=aimag(bc_sp(irow,icol))
           ddb_lw%val_fs(1,jndex,iblok)=real(bc_sp(irow,icol))
           ddb_lw%val_fs(2,jndex,iblok)=-aimag(bc_sp(irow,icol))
         else if (jblok /=0 .and. ipert2 == natom+2) then
           ddb_lw%val_fs(1,index,jblok)=real(bc_sp(irow,icol))
           ddb_lw%val_fs(2,index,jblok)=aimag(bc_sp(irow,icol))
           ddb_lw%val_fs(1,jndex,jblok)=real(bc_sp(irow,icol))
           ddb_lw%val_fs(2,jndex,jblok)=-aimag(bc_sp(irow,icol))
         else if (lblok /=0 .and. ipert2 == natom+5) then
           ddb_lw%val_fs(1,index,lblok)=real(bc_sp(irow,icol))
           ddb_lw%val_fs(2,index,lblok)=aimag(bc_sp(irow,icol))
           ddb_lw%val_fs(1,jndex,lblok)=real(bc_sp(irow,icol))
           ddb_lw%val_fs(2,jndex,lblok)=-aimag(bc_sp(irow,icol))
         end if

       end do
     end do
   end do
 end do

 end subroutine berrycurv_sp
!!***

!!****f* m_ddb_magpen/berrycurv_pp
!! NAME
!! berrycurv_pp
!!
!! FUNCTION
!! Calculate the Berry curvature of the phonon-phonon Hessian
!! (at constrained magnetic moments)
!!
!! INPUTS
!! blkval(2,3*mpert*3*mpert*3*mpert,nblok)=  Third-order derivative matrices
!!  In our case, the nblok is restricted to iblok
!! kblok= index of the current block
!! invbarmagsus(ndim,ndim)= Inverse of the penalized spin-sussceptibility tensor
!! mpatpol(2) = Atoms on which the magnetic penalty has been applied
!! mpdir(3) = Directions along which the spin-degrees of freedom have been stiffened
!! mpert =maximum number of ipert
!! natom= number of atoms in unit cell
!! nblok= number of blocks in the DDB
!! nmdir= number of directions along which the magnetic penalty was applied
!! ndim= dimension of the square susceptibilities
!! prtvol= control the volume of information written on output
!!
!! OUTPUT
!!
!! SOURCE

 subroutine berrycurv_pp(barmagsus,bc_barmagsus,bc_sp,ddb_lw,kblok,&
& mpert,natom,ndim,qeq0,ucvol,zfield)

!Arguments -------------------------------
!scalars
 integer,intent(in) :: kblok,mpert,natom,ndim
 real(dp),intent(in) :: ucvol
 logical,intent(in) :: qeq0
!arrays
 type(ddb_type),intent(inout) :: ddb_lw
 complex(dpc),intent(in) :: barmagsus(ndim,ndim)
 complex(dpc),intent(in) :: bc_barmagsus(ndim,ndim)
 complex(dpc),intent(in) :: bc_sp(ndim,(natom+5)*3)
 complex(dpc),intent(in) :: zfield(ndim,(natom+5)*3)
!Local variables -------------------------
!scalars
 integer :: icol,idir1,idir2,idir3,index,ipert1,ipert2,ipert3,irow
 complex(dpc), parameter :: ione=(0.d0,1.d0)
 complex(dpc) :: cval
!arrays
 complex(dpc) :: bc_barpp((natom+5)*3,(natom+5)*3), bc_pp((natom+5)*3,(natom+5)*3)
 complex(dpc) :: term((natom+5)*3,(natom+5)*3,3)

! *********************************************************************

!Extract the frequency derivative of the penalized 2nd order nonmagnetic quantities
 ipert3= natom + 9
 idir3= 1
 do ipert2= 1, natom+5
   do idir2= 1, 3
     icol=( ipert2-1)*3 + idir2
     do ipert1= 1, natom+5
       do idir1= 1, 3
         irow=( ipert1-1)*3 + idir1
         index = idir1 + &
       & 3*((ipert1 - 1) + mpert*((idir2 - 1) + &
       & 3*((ipert2 -1 ) + mpert*((idir3 - 1) + 3*(ipert3 - 1)))))

         bc_barpp(irow,icol)= cmplx(ddb_lw%val(1,index,kblok),ddb_lw%val(2,index,kblok),kind=dpc)

       end do
     end do
   end do
 end do

!Calculate the different terms entering the Berry curvature
 term(:,:,1)=matmul(transpose(conjg(bc_sp)),matmul(barmagsus,zfield))
 term(:,:,2)=matmul(transpose(conjg(zfield)),matmul(bc_barmagsus,zfield))
 term(:,:,3)=matmul(transpose(conjg(zfield)),matmul(barmagsus,bc_sp))

 bc_pp(:,:)= bc_barpp(:,:) + term(:,:,1) + term(:,:,2) + term(:,:,3)

!Apply factors to convert derivatives of energy into susceptibilities
!Born charges
 if (qeq0) then
   ipert1= natom + 2
   do ipert2= 1, natom
     do idir2= 1, 3
       icol=(ipert2-1)*3 + idir2
       do idir1= 1, 3
         irow=(ipert1-1)*3 + idir1
         cval=bc_pp(irow,icol)
         bc_pp(irow,icol)=-one*cval
         cval=bc_pp(icol,irow)
         bc_pp(icol,irow)=-one*cval
       end do
     end do
   end do
 end if

!MR: Not sure why this is different from the electrical charges,                 |  --------------------------------------------------------------------------------
!but is needed to reproduce freqflag=3 numbers
!Magnetic charges induced by atomic displacement
! ipert1= natom + 5
! do ipert2= 1, natom
!   do idir2= 1, 3
!     icol=( ipert2-1)*3 + idir2
!     do idir1= 1, 3
!       irow=( ipert1-1)*3 + idir1
!       cval=bc_pp(irow,icol)
!       bc_pp(irow,icol)=-cval
!       cval=bc_pp(icol,irow)
!       bc_pp(icol,irow)=-cval
!     end do
!   end do
! end do

!Dielectric tensor
 if (qeq0) then
   ipert1= natom + 2
   ipert2= natom + 2
   do idir2= 1, 3
     icol=( ipert2-1)*3 + idir2
     do idir1= 1, 3
       irow=( ipert1-1)*3 + idir1
       cval=bc_pp(irow,icol)
       bc_pp(irow,icol)=-four_pi/ucvol*cval
     end do
   end do
 end if

!Magnetoelectric susceptibility
 if (qeq0) then
   ipert1= natom + 5
   ipert2= natom + 2
   do idir2= 1, 3
     icol=( ipert2-1)*3 + idir2
     do idir1= 1, 3
       irow=( ipert1-1)*3 + idir1
       cval=bc_pp(irow,icol)
       bc_pp(irow,icol)=-cval/ucvol
       cval=bc_pp(icol,irow)
       bc_pp(icol,irow)=-cval/ucvol
     end do
   end do
 end if

!Magnetic susceptibility
  ipert1= natom + 5
  ipert2= natom + 5
  do idir2= 1, 3
    icol=( ipert2-1)*3 + idir2
    do idir1= 1, 3
      irow=( ipert1-1)*3 + idir1
      cval=bc_pp(irow,icol)
      bc_pp(irow,icol)=-cval/ucvol
    end do
  end do

!Store the FM flavor in the DDB object
 do ipert2= 1, natom+5
   do idir2= 1, 3
     icol=( ipert2-1)*3 + idir2
     do ipert1= 1, natom+5
       do idir1= 1, 3
         irow=( ipert1-1)*3 + idir1
         index = idir1 + &
       & 3*((ipert1 - 1) + mpert*((idir2 - 1) + &
       & 3*((ipert2 -1 ) + mpert*((idir3 - 1) + 3*(ipert3 - 1)))))
         ddb_lw%val_fs(1,index,kblok)=real(bc_pp(irow,icol))
         ddb_lw%val_fs(2,index,kblok)=aimag(bc_pp(irow,icol))
       end do
     end do
   end do
 end do

 end subroutine berrycurv_pp
!!***

!!****f* m_ddb_magpen/mp_d3etot_print
!! NAME
!! mp_d3etot_print
!!
!! FUNCTION
!! Write on output file the fixed- and relaxed-spin susceptibilities
!! Only macroscopic quantities are printed if prtvol=1
!!
!! INPUTS
!! blkval= 2nd-order susceptibilities matrix
!! kblok= index of the current block
!! opt= 1 write the frozen-spin second-order quantities
!!      2 write the relaxed-spin second-order quantities
!! omega= frequency of the perturbation
!! qphon= momentum wave-vector
!! ucvol= unit-cell volume
!!
!! OUTPUT
!!
!! SOURCE

 subroutine mp_d3etot_print(ddb_lw,blkval,kblok,mpert,natom,nblok,opt,omega,prtvol,qeq0,qphnrm,qphon,ucvol,msize)

!Arguments -------------------------------
!scalars
 class(ddb_type),intent(in) :: ddb_lw
 integer,intent(in) :: kblok,mpert,natom,nblok,opt,prtvol,msize
 logical,intent(in) :: qeq0
 real(dp),intent(in) :: ucvol
!arrays
 real(dp),intent(in) :: omega(3)
 real(dp),intent(in) :: blkval(2,msize,nblok)
 real(dp),intent(inout) :: qphnrm(3),qphon(3,3)

!Local variables -------------------------
!scalars
 integer :: iblok,idir1,idir2,idir3,ipert1,ipert2,ipert3,irow,icol
 integer :: rftyp,index,tmp
 character(len=1000) :: msg
!arrays
 integer :: rfelfd(4),rfmagn(4),rfphon(4),rfstrs(4),rffreq(4)
 real(dp) :: val(2)
 character(len=1) :: cart(3)=(/'x','y','z'/)

! *********************************************************************

 rfelfd(:)=0
 rfphon(:)=0
 rfstrs(:)=0
 rfmagn(:)=0
 rffreq(:)=0
 rffreq(3)=1
 rftyp = 33

 ipert3= natom + 9
 idir3= 1
 tmp=opt !
 !IFCs
 if (prtvol>1) then
   rfphon(1:2)=1
   call ddb_lw%get_block(iblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, rftyp, omega=omega, &
  & rffreq=rffreq)
   if (iblok/=0.and.iblok==kblok) then
!     if (opt==1) then
       call wrtout([ab_out,std_out], ' Frozen-spin Berry curvature of interatomic force constants')
!     else if (opt==2) then
!       call wrtout([ab_out,std_out], ' Relaxed-spin Berry curvature of interatomic force constants')
!     end if
     call wrtout([ab_out,std_out], '  atom1  dir  atom2  dir        Real              Imag')
     do ipert1= 1, natom
       do idir1= 1, 3
         irow=( ipert1-1)*3 + idir1
         do ipert2= 1, natom
           do idir2= 1, 3
             icol=( ipert2-1)*3 + idir2
             index = idir1 + &
               & 3*((ipert1 - 1) + mpert*((idir2 - 1) + &
               & 3*((ipert2 -1 ) + mpert*((idir3 - 1) + 3*(ipert3 - 1)))))
             val(:)=blkval(:,index,kblok)
             write(msg,'(2(i4,4x,a2,2x),2x,2es18.9)') &
           & ipert1, cart(idir1), ipert2, cart(idir2), val(1), val(2)
             call wrtout([ab_out,std_out], msg)
           end do
         end do
         call wrtout([ab_out,std_out], ' ')
       end do
     end do
   end if
 end if

 if (qeq0) then

   !Born charges
   rfphon(1:2)=1
   rfelfd(1:2)=2
   call ddb_lw%get_block(iblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, rftyp, omega=omega, &
 & rffreq=rffreq)
   if (iblok/=0.and.iblok==kblok) then
!     if (opt==1) then
       call wrtout([ab_out,std_out], ' Frozen-spin Berry curvature of Born effective charges')
!     else if (opt==2) then
!       call wrtout([ab_out,std_out], ' Relaxed-spin Berry curvature of Born effective charges')
!     end if
     call wrtout([ab_out,std_out], ' E-dir      atom   dir        Real              Imag')
     ipert1= natom + 2
     do idir1= 1, 3
       do ipert2= 1, natom
         do idir2= 1, 3
           index = idir1 + &
             & 3*((ipert1 - 1) + mpert*((idir2 - 1) + &
             & 3*((ipert2 -1 ) + mpert*((idir3 - 1) + 3*(ipert3 - 1)))))
           val(:)=blkval(:,index,kblok)
           write(msg,'(3x,a2,7x,i3,4x,a2,2x,2es18.9)') &
         & cart(idir1), ipert2, cart(idir2), val(1), val(2)
           call wrtout([ab_out,std_out], msg)
         end do
       end do
       call wrtout([ab_out,std_out], ' ')
     end do
   end if

   !Dielectric tensor
   iblok=0
   rfphon(:)=0
   rfelfd(1:2)=2
   call ddb_lw%get_block(iblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, rftyp, omega=omega, &
 & rffreq=rffreq)
   if (iblok/=0.and.iblok==kblok) then
!     if (opt==1) then
       call wrtout([ab_out,std_out], ' Frozen-spin Berry curvature of clamped-ion dielectric tensor')
!     else if (opt==2) then
!       call wrtout([ab_out,std_out], ' Relaxed-spin Berry curvature of clamped-ion dielectric tensor')
!     end if
     call wrtout([ab_out,std_out], '  dir  dir        Real              Imag')
     ipert1= ddb_lw%natom + 2
     ipert2= ddb_lw%natom + 2
     do idir2= 1, 3
       do idir1= 1, 3
         index = idir1 + &
           & 3*((ipert1 - 1) + mpert*((idir2 - 1) + &
           & 3*((ipert2 -1 ) + mpert*((idir3 - 1) + 3*(ipert3 - 1)))))
         val(:)=blkval(:,index,kblok)
         write(msg,'(2x,a2,3x,a2,2x,2es18.9)' ) cart(idir1), cart(idir2), &
       & val(1), val(2)
         call wrtout([ab_out,std_out], msg)
       end do
       call wrtout([ab_out,std_out], ' ')
     end do
   end if

   !Magnetoelectric susceptibility
   iblok=0
   rfphon(:)=0
   rfelfd(1)=0
   rfelfd(2)=2
   rfmagn(1)=1
   rfmagn(2)=0
   call ddb_lw%get_block(iblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, rftyp, omega=omega, &
 & rfmagn=rfmagn,rffreq=rffreq)
   if (iblok/=0.and.iblok==kblok) then
!     if (opt==1) then
       call wrtout([ab_out,std_out], ' Frozen-spin Berry curvature of clamped-ion magnetoelectric susceptibility')
!     else if (opt==2) then
!       call wrtout([ab_out,std_out], ' Relaxed-spin Berry curvature of clamped-ion magnetoelectric susceptibility')
!     end if
     call wrtout([ab_out,std_out], ' M-dir E-dir        Real              Imag')
     ipert1= ddb_lw%natom + 5
     ipert2= ddb_lw%natom + 2
     do idir2= 1, 3
       do idir1= 1, 3
         index = idir1 + &
           & 3*((ipert1 - 1) + mpert*((idir2 - 1) + &
           & 3*((ipert2 -1 ) + mpert*((idir3 - 1) + 3*(ipert3 - 1)))))
         val(:)=blkval(:,index,kblok)/ucvol
         write(msg,'(2x,a2,3x,a2,2x,2es18.9)' ) cart(idir1), cart(idir2), &
       & val(1), val(2)
         call wrtout([ab_out,std_out], msg)
       end do
       call wrtout([ab_out,std_out], ' ')
     end do
   end if

 end if

 !Magnetic susceptibility
 iblok=0
 rfphon(:)=0
 rfelfd(:)=0
 rfmagn(1)=1
 rfmagn(2)=1
 call ddb_lw%get_block(iblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, rftyp, omega=omega, &
& rfmagn=rfmagn,rffreq=rffreq)
 if (iblok/=0.and.iblok==kblok) then
!   if (opt==1) then
     call wrtout([ab_out,std_out], ' Frozen-spin Berry curvature of clamped-ion magnetic susceptibility')
!   else if (opt==2) then
!     call wrtout([ab_out,std_out], ' Relaxed-spin Berry curvature of clamped-ion magnetic susceptibility')
!   end if
   call wrtout([ab_out,std_out], '  dir  dir        Real              Imag')
   ipert1= ddb_lw%natom + 5
   ipert2= ddb_lw%natom + 5
   do idir2= 1, 3
     do idir1= 1, 3
       index = idir1 + &
         & 3*((ipert1 - 1) + mpert*((idir2 - 1) + &
         & 3*((ipert2 -1 ) + mpert*((idir3 - 1) + 3*(ipert3 - 1)))))
       val(:)=blkval(:,index,kblok)/ucvol
       write(msg,'(2x,a2,3x,a2,2x,2es18.9)' ) cart(idir1), cart(idir2), &
     & val(1), val(2)
       call wrtout([ab_out,std_out], msg)
     end do
     call wrtout([ab_out,std_out], ' ')
   end do
 end if

 !Magnetic Born effective charges
 iblok=0
 rfphon(1)=1
 rfelfd(:)=0
 rfmagn(1)=0
 rfmagn(2)=1
 call ddb_lw%get_block(iblok, qphon, qphnrm, rfphon, rfelfd, rfstrs, rftyp, omega=omega, &
& rfmagn=rfmagn,rffreq=rffreq)
 if (iblok/=0.and.iblok==kblok) then
!   if (opt==1) then
     call wrtout([ab_out,std_out], ' Frozen-spin Berry curvature of magnetic Born effective charges')
!   else if (opt==2) then
!     call wrtout([ab_out,std_out], ' Relaxed-spin Berry curvature of magnetic Born effective charges')
!   end if
   call wrtout([ab_out,std_out], ' atom   dir     B-dir        Real              Imag')

   ipert2= ddb_lw%natom + 5
   do ipert1= 1, natom
     do idir1= 1, 3
       do idir2= 1, 3
         index = idir1 + &
           & 3*((ipert1 - 1) + mpert*((idir2 - 1) + &
           & 3*((ipert2 -1 ) + mpert*((idir3 - 1) + 3*(ipert3 - 1)))))
         val(:)=blkval(:,index,kblok)
         write(msg,'(i3,4x,a2,7x,a2,2x,2es18.9)') &
       & ipert1, cart(idir1), cart(idir2), val(1), val(2)
         call wrtout([ab_out,std_out], msg)
       end do
     end do
     call wrtout([ab_out,std_out], ' ')
   end do
 end if

 end subroutine mp_d3etot_print
!!***

!!****f* m_ddb_magpen/non_analytic_correction RG
!! NAME
!!  non_analytic_correction
!!
!! FUNCTION
!!  Add (opt=1) or remove (opt=0) the non-analytical (LO-TO-like) correction to
!!  the second-order derivatives at q->0, for a single limiting direction qvec.
!!  The correction is built from the (electric + spin) Born effective charges and
!!  forces, screened by q.epsilon.q (epsilon-only screening).
!!
!! INPUTS
!!  iblok= index of the DDB block to correct
!!  mpatpol(2)= first and last magnetic atom of the penalty
!!  mpdir(3)= active magnetic directions (1=active, 0=inactive)
!!  mpert= maximum number of perturbations
!!  natom= number of atoms in the unit cell
!!  ndim= dimension of the square spin susceptibilities (nmat*nmdir)
!!  nmdir= number of active magnetic directions
!!  opt= 1 add the correction / 0 remove the correction
!!  qvec(3)= limiting q->0 direction (Cartesian) along which the correction is built
!!  ucvol= unit cell volume
!!
!! SIDE EFFECTS
!!  blkval_fs= second-order derivatives, corrected in place
!!
!! SOURCE

 subroutine non_analytic_correction(iblok,mpatpol,mpdir,mpert,&
& natom,ndim,nmdir,opt,qvec,ucvol,blkval_fs)

!Arguments -------------------------------
!scalars
 integer,intent(in) :: iblok,mpert,natom,nmdir,ndim,opt
 real(dp),intent(in) :: ucvol
!arrays
 integer,intent(in) :: mpatpol(2),mpdir(3)
 real(dp),intent(in) :: qvec(3)
 real(dp),intent(inout),optional :: blkval_fs(2,3,mpert,3,mpert,1)

!Local variables -------------------------
!scalars
 integer :: iat1,iat2,icol,idir1,idir2,ipert1,ipert2,irow
 integer :: ipert1_red,ipert2_red,idir1_red,idir2_red
 complex(dpc) :: correction,dielecq
 character(len=500) :: msg
!arrays
 complex(dpc) :: dielec(3,3),bornA(3,3*natom),forcesA(3*natom,3)
 complex(dpc) :: bornAq(3*natom),forcesAq(3*natom)
 complex(dpc) :: bornS(3,ndim),forcesS(ndim,3)
 complex(dpc) :: bornSq(ndim),forcesSq(ndim)

! *********************************************************************

!Extract the dielectric tensor (already converted to epsilon by to_d2etot with
!option=1) from the electric-field/electric-field block.
 ipert1= natom + 2
 ipert2= natom + 2
 do idir2= 1, 3
   do idir1= 1, 3
     dielec(idir1,idir2)= cmplx(blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok), &
   & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),kind=dpc)
   end do
 end do

!Project the dielectric tensor onto the limiting direction (a scalar)
 dielecq= sum( qvec * matmul(dielec,qvec) )

!Guard against a vanishing q.epsilon.q (would blow up the correction)
 if (abs(dielecq) < tol12) then
   write(msg,'(3a)') 'q.epsilon.q is (nearly) zero along this direction.',ch10,&
&  'Cannot apply the non-analytical correction.'
   ABI_ERROR(msg)
 end if

!Atomic Born effective charges and forces, and their projection
 ipert1= natom + 2
 do ipert2= 1, natom
   do idir2= 1, 3
     icol=(ipert2-1)*3 + idir2
     do idir1= 1, 3
       irow= idir1
       bornA(irow,icol)= cmplx(blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok), &
     & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),kind=dpc)
       forcesA(icol,irow)= cmplx(blkval_fs(1,idir2,ipert2,idir1,ipert1,iblok), &
     & blkval_fs(2,idir2,ipert2,idir1,ipert1,iblok),kind=dpc)
     end do
   end do
 end do

 bornAq= matmul(qvec,bornA)
 forcesAq= matmul(forcesA,qvec)

!Spin Born effective charges and forces, and their projection
 ipert1= natom + 2
 ipert2_red= 0
 do iat2= mpatpol(1), mpatpol(2)
   ipert2= natom + 11 + iat2
   ipert2_red= ipert2_red + 1
   idir2_red= 0
   do idir2= 1, 3
     if (mpdir(idir2)==0) cycle
     idir2_red= idir2_red + 1
     icol= idir2_red + (ipert2_red-1)*nmdir
     do idir1= 1, 3
       irow= idir1
       bornS(irow,icol)= cmplx(blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok), &
     & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),kind=dpc)
       forcesS(icol,irow)= cmplx(blkval_fs(1,idir2,ipert2,idir1,ipert1,iblok), &
     & blkval_fs(2,idir2,ipert2,idir1,ipert1,iblok),kind=dpc)
     end do
   end do
 end do

 bornSq= matmul(qvec,bornS)
 forcesSq= matmul(forcesS,qvec)

!Phonon-phonon part
 do ipert2= 1, natom
   do idir2= 1, 3
     icol=(ipert2-1)*3 + idir2
     do ipert1= 1, natom
       do idir1= 1, 3
         irow= (ipert1-1)*3 + idir1
         if (opt == 1) then
           correction= cmplx(blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok), &
         & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),kind=dpc) + four_pi/ucvol/dielecq * &
         & forcesAq(irow)*bornAq(icol)
         else if (opt == 0) then
           correction= cmplx(blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok), &
         & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),kind=dpc) - four_pi/ucvol/dielecq * &
         & forcesAq(irow)*bornAq(icol)
         end if
         blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok)= real(correction)
         blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok)= aimag(correction)
       end do
     end do
   end do
 end do

!Spin-spin part
 ipert2_red= 0
 do iat2= mpatpol(1), mpatpol(2)
   ipert2= natom + 11 + iat2
   ipert2_red= ipert2_red + 1
   idir2_red= 0
   do idir2= 1, 3
     if (mpdir(idir2)==0) cycle
     idir2_red= idir2_red + 1
     icol=idir2_red+(ipert2_red-1)*nmdir
     ipert1_red= 0
     do iat1= mpatpol(1), mpatpol(2)
       ipert1= natom + 11 + iat1
       ipert1_red= ipert1_red + 1
       idir1_red= 0
       do idir1= 1, 3
         if (mpdir(idir1)==0) cycle
         idir1_red= idir1_red + 1
         irow=idir1_red+(ipert1_red-1)*nmdir
         if (opt == 1) then
           correction= cmplx(blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok), &
         & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),kind=dpc) + four_pi/ucvol/dielecq * &
         & forcesSq(irow)*bornSq(icol)
         else if (opt == 0) then
           correction= cmplx(blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok), &
         & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),kind=dpc) - four_pi/ucvol/dielecq * &
         & forcesSq(irow)*bornSq(icol)
         end if
         blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok)= real(correction)
         blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok)= aimag(correction)
       end do
     end do
   end do
 end do

!Spin-phonon part
 do ipert2= 1, natom
   do idir2= 1, 3
     icol=(ipert2-1)*3 + idir2
     ipert1_red= 0
     do iat1= mpatpol(1), mpatpol(2)
       ipert1= natom + 11 + iat1
       ipert1_red= ipert1_red + 1
       idir1_red= 0
       do idir1= 1, 3
         if (mpdir(idir1)==0) cycle
         idir1_red= idir1_red + 1
         irow=idir1_red+(ipert1_red-1)*nmdir
         if (opt == 1) then
           correction= cmplx(blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok), &
         & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),kind=dpc) + four_pi/ucvol/dielecq * &
         & forcesSq(irow)*bornAq(icol)
         else if (opt == 0) then
           correction= cmplx(blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok), &
         & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),kind=dpc) - four_pi/ucvol/dielecq * &
         & forcesSq(irow)*bornAq(icol)
         end if
         blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok)= real(correction)
         blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok)= aimag(correction)
       end do
     end do
   end do
 end do

!Phonon-spin part
 ipert2_red= 0
 do iat2= mpatpol(1), mpatpol(2)
   ipert2= natom + 11 + iat2
   ipert2_red= ipert2_red + 1
   idir2_red= 0
   do idir2= 1, 3
     if (mpdir(idir2)==0) cycle
     idir2_red= idir2_red + 1
     icol=idir2_red+(ipert2_red-1)*nmdir
     do ipert1= 1, natom
       do idir1= 1, 3
         irow= (ipert1-1)*3 + idir1
         if (opt == 1) then
           correction= cmplx(blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok), &
         & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),kind=dpc) + four_pi/ucvol/dielecq * &
         & forcesAq(irow)*bornSq(icol)
         else if (opt == 0) then
           correction= cmplx(blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok), &
         & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),kind=dpc) - four_pi/ucvol/dielecq * &
         & forcesAq(irow)*bornSq(icol)
         end if
         blkval_fs(1,idir1,ipert1,idir2,ipert2,iblok)= real(correction)
         blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok)= aimag(correction)
       end do
     end do
   end do
 end do

 end subroutine non_analytic_correction
!!***


!----------------------------------------------
!----------------------------------------------
!----------------------------------------------


!    !!****f* m_ddb_magpen/non_analytic_correction_extended
! !! NAME
! !!  non_analytic_correction
! !!
! !! FUNCTION
! !!  Add the non analytic corrections to the second-order derivatives
! !!  at q->0.
! !!ñ
! !! INPUTS
! !!  blkval_fs
! !!  natom= number of atoms in the unit cell
! !!  ndim = dimension of the square susceptibilities
! !! opt = 1 (add  the corrections)
! !! opt = 0 (remove the corrections)
! !! OUTPUT
! !!  blkval_fs
! !!
! !!
! !! SOURCE

!    subroutine non_analytic_correction_extended(iblok,mpatpol,mpdir,mpert,&
!    & natom,ndim,nph2l,nmdir,opt,qph2l,ucvol,blkval_fs)


! !Arguments -------------------------------
! !scalars
!       integer,intent(in) :: iblok,mpert,natom,nmdir,ndim,nph2l,opt
!       real(dp),intent(in) :: ucvol
! !arrays
!       real(dp),intent(in) :: qph2l(3, nph2l)
!       integer,intent(in) :: mpatpol(2),mpdir(3)
!       real(dp),intent(inout),optional :: blkval_fs(2,3,mpert,3,mpert,1)
! !Local variables -------------------------
! !scalars
!       integer :: iat1,iat2,icol,idir1,idir2,ipert1,ipert2,irow,i,ii,j
!       integer :: ipert1_red,ipert2_red,idir1_red,idir2_red
!       complex(dpc) :: correction,dielecq,macmagsusq,magnetoelecq,magnetoelec_trq
!       character(len=1000) :: msg
! !arrays
!       complex(dpc) :: MMatrix(2,2), InvMMatrix(2,2)
!       complex(dpc) :: d2elec(3,3), dielec(3,3),Idty(3,3),bornA(6,3*natom),forcesA(3*natom,6),macmagsus(3,3),magnetoelec(3,3),magnetoelec_tr(3,3)
!       complex(dpc) :: bornAq(3*natom),forcesAq(3*natom)
!       complex(dpc) :: bornS(6,ndim),forcesS(ndim,6)
!       complex(dpc) :: bornA_project(2,3*natom),forcesA_project(3*natom,2), bornS_project(2,ndim),forcesS_project(ndim,2) 
!       complex(dpc) :: correctionsoloA(3*natom,3*natom), correctionsoloS(ndim,ndim), correctionsoloSA(ndim,3*natom) ,correctionsoloAS(3*natom,ndim)
!       real(dp):: qvec(3), P(6,2), P_tr(2,6)

! !! for the moment lets choose only the first q vector in qph2l
! !! TO DO: NORMALIZATION OF THIS VECTORS
!       qvec = qph2l(:,1)

! !! Construct the 6x6 M matrix (Resta'2011)

!       !! Dielectric tensor and project (Physical!!)
!       ipert2= natom + 2
!       ipert1 = natom + 2
!       do idir2 = 1, 3
!          do idir1 = 1, 3
!             d2elec(idir1,idir2)=  cmplx(blkval_fs(1,idir1,ipert1,idir2, ipert2,iblok), &
!             & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),16)
!             dielec(idir1,idir2) = d2elec(idir1,idir2) !!
!          end do
!       end do

!       dielecq = sum( qvec * matmul(dielec, qvec) )


!       !! Macroscopic Magnetic Susceptibility and project

!       ipert1= natom + 5
!       ipert2= natom + 5
!       do idir2= 1, 3
!          do idir1= 1, 3
!             macmagsus(idir1,idir2) =  cmplx(blkval_fs(1,idir1,ipert1,idir2, ipert2,iblok), &
!             & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),16) / ucvol !! Add the volumnes, not donde  in ddb%to_2etot
!          end do
!       end do

!       macmagsusq = sum( qvec * matmul(macmagsus, qvec) )


!       !! Magnetoelectric tensor and project

!       ipert1= natom + 2
!       ipert2= natom + 5
!       do idir2= 1, 3
!          do idir1= 1, 3
!             magnetoelec(idir1,idir2) = cmplx(blkval_fs(1,idir1,ipert1,idir2, ipert2,iblok), &
!             & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),16) / ucvol
!             magnetoelec_tr(idir2,idir1) = cmplx(blkval_fs(1,idir2,ipert2,idir1, ipert1,iblok), &
!             & blkval_fs(2,idir2,ipert2,idir1,ipert1,iblok),16) / ucvol
!          end do
!       end do

!       magnetoelecq = sum( qvec * matmul(magnetoelec, qvec) )
!       magnetoelec_trq = sum( qvec * matmul(magnetoelec_tr, qvec) )

!       !! Construct the 2x2 M Matrix  and invert

!       MMatrix(1,1) = dielecq
!       MMatrix(1,2) = magnetoelecq !! Puede que esto sea al revés?
!       MMatrix(2,1) = magnetoelec_trq
!       MMatrix(2,2) = macmagsusq

!       !! Analytic formula for a 2x2 matrix inversion
!       InvMMatrix(1,1) =  MMatrix(2,2) / (MMatrix(1,1)*MMatrix(2,2) - MMatrix(1,2)*MMatrix(2,1))
!       InvMMatrix(1,2) = -MMatrix(1,2) / (MMatrix(1,1)*MMatrix(2,2) - MMatrix(1,2)*MMatrix(2,1))
!       InvMMatrix(2,1) = -MMatrix(2,1) / (MMatrix(1,1)*MMatrix(2,2) - MMatrix(1,2)*MMatrix(2,1))
!       InvMMatrix(2,2) =  MMatrix(1,1) / (MMatrix(1,1)*MMatrix(2,2) - MMatrix(1,2)*MMatrix(2,1))

! ! Build projector P
!       P = (0)
!       P_tr = (0)
!       do i = 1, 3
!          P(i,1) = qvec(i) 
!          P(i+3,2) = qvec(i)
!          P_tr(1,i) = qvec(i)
!          P_tr(2,i+3) = qvec(i)
!       end do

! !! Atomic born effective charges and forces (Electric and Magnetic) and project
!       i = 0
!       do ipert1=natom+2,natom+5
!          !exclude strain perturbation
!          if (ipert1==natom+3.or.ipert1==natom+4) cycle
!          do ipert2= 1, natom
!             do idir2 = 1, 3
!                icol=(ipert2-1)*3 + idir2
!                do idir1 = 1, 3
!                   irow= idir1 + i !! When ipert1=natom+2 (i=0), When ipert1=natom+5 (i=3),
!                   bornA(irow,icol)=  cmplx(blkval_fs(1,idir1,ipert1,idir2, ipert2,iblok), &
!                   & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),16)
!                   forcesA(icol,irow)=  cmplx(blkval_fs(1,idir2,ipert2,idir1, ipert1,iblok), &
!                   & blkval_fs(2,idir2,ipert2,idir1,ipert1,iblok),16)
!                end do
!             end do
!          end do
!          i = i +3
!       end do

!       bornAq = matmul(qvec,BornA(1:3, :)) !! PARA ELEIMINAR LA PARTE DE SOLO CAMPO ELECTRICO QUE CALCULA ANADDB STANDARD
!       forcesAq = matmul(forcesA(:, 1:3),qvec)

!       bornA_project = matmul(P_tr,BornA) 
!       forcesA_project = matmul(forcesA,P)


! !! Spin born effective charges and forces (Electric and Magnetic)  and project
!       i = 0
!       do ipert1=natom+2,natom+5
!          !exclude strain perturbation
!          if (ipert1==natom+3.or.ipert1==natom+4) cycle
!          ipert2_red = 0
!          do iat2= mpatpol(1), mpatpol(2)
!             ipert2= natom + 11 + iat2
!             ipert2_red= ipert2_red + 1
!             idir2_red = 0
!             do idir2 = 1, 3
!                if(mpdir(idir2)==0) cycle
!                idir2_red= idir2_red + 1
!                icol = idir2_red + (ipert2_red-1)*nmdir
!                do idir1 = 1, 3
!                   irow= idir1 + i !! When ipert1=natom+2 (i=0), When ipert1=natom+5 (i=3),
!                   bornS(irow,icol)=  cmplx(blkval_fs(1,idir1,ipert1,idir2, ipert2,iblok), &
!                   & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),16)
!                   forcesS(icol,irow)=  cmplx(blkval_fs(1,idir2,ipert2,idir1, ipert1,iblok), &
!                   & blkval_fs(2,idir2,ipert2,idir1,ipert1,iblok),16)
!                   ! write(msg,'(a,a,a,a,a,4(I3,1X),a,a,es16.8,a,es16.8,a,a)') ch10, &
!                   !    repeat('=',80), ch10, ch10, &
!                   !    ' NAC: ip1 id1 ip2 id2 = ', &
!                   !    irow, icol, ipert2, idir2, &
!                   !    ' Spin Z = (', &
!                   !    '', &                 ! empty string for clean separation
!                   !    real(forcesS(icol,irow)), &
!                   !    ',', &
!                   !    aimag(forcesS(icol,irow)), &
!                   !    ')', &
!                   !    ch10
!                   ! call wrtout([std_out, ab_out], msg)
!                end do
!             end do
!          end do
!          i = i +3
!       end do

!       bornS_project = matmul(P_tr,BornS) 
!       forcesS_project = matmul(forcesS,P)


! !! ADDING THE CORRECTIONS !!!!
! !Now we take only the Phonon part and add the corrections

!       correctionsoloA = four_pi / ucvol * matmul(forcesA_project,matmul(InvMMatrix,bornA_project)) !! 3Nx3N matrix

!       do ipert2= 1, natom
!          do idir2 = 1, 3
!             icol=(ipert2-1)*3 + idir2
!             do ipert1 = 1, natom
!                do idir1 = 1, 3
!                   irow= (ipert1-1)*3 + idir1
!                   if (opt == 1) then
!                      correction = cmplx(blkval_fs(1,idir1,ipert1,idir2, ipert2,iblok), &
!                      & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),16) + correctionsoloA(irow,icol) !! Debería ser un número
!                   else if (opt == 0) then !! REMOVE ONLY THE ELECTRIC PART THAT ANADDB ALREADY COMMPUTES
!                      correction = cmplx(blkval_fs(1,idir1,ipert1,idir2, ipert2,iblok), &
!                      & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),16) - four_pi / ucvol / dielecq *&
!                      & forcesAq(irow)*bornAq(icol) !!Deberia ser un numero
!                   end if
!                   blkval_fs(1,idir1,ipert1,idir2, ipert2,iblok) = real(correction)
!                   blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok) = aimag(correction)
!                end do
!             end do
!          end do
!       end do


! !Now the spin part aand add the corrections


!       correctionsoloS = four_pi / ucvol  * matmul(forcesS_project,matmul(InvMMatrix,bornS_project)) !! ndimxndim Matrix

!       ipert2_red= 0
!       do iat2= mpatpol(1), mpatpol(2)
!          ipert2= natom + 11 + iat2
!          ipert2_red= ipert2_red + 1
!          idir2_red= 0
!          do idir2= 1, 3
!             if (mpdir(idir2)==0) cycle
!             idir2_red= idir2_red + 1
!             icol=idir2_red+(ipert2_red-1)*nmdir
!             ipert1_red=0
!             do iat1= mpatpol(1), mpatpol(2)
!                ipert1= natom + 11 + iat1
!                ipert1_red= ipert1_red + 1
!                idir1_red= 0
!                do idir1= 1, 3
!                   if (mpdir(idir1)==0) cycle
!                   idir1_red=idir1_red+1
!                   irow=idir1_red+(ipert1_red-1)*nmdir
!                   correction = cmplx(blkval_fs(1,idir1,ipert1,idir2, ipert2,iblok), &
!                   & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),16) + correctionsoloS(irow,icol)
!                   blkval_fs(1,idir1,ipert1,idir2, ipert2,iblok) = real(correction)
!                   blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok) = aimag(correction)
!                end do
!             end do
!          end do
!       end do

! !Spin-phonon part

!       correctionsoloSA = four_pi / ucvol  * matmul(forcesS_project,matmul(InvMMatrix,bornA_project)) 

!       do ipert2= 1, natom
!          do idir2 = 1, 3
!             icol=(ipert2-1)*3 + idir2
!             ipert1_red=0
!             do iat1= mpatpol(1), mpatpol(2)
!                ipert1= natom + 11 + iat1
!                ipert1_red= ipert1_red + 1
!                idir1_red= 0
!                do idir1= 1, 3
!                   if (mpdir(idir1)==0) cycle
!                   idir1_red=idir1_red+1
!                   irow=idir1_red+(ipert1_red-1)*nmdir
!                   correction = cmplx(blkval_fs(1,idir1,ipert1,idir2, ipert2,iblok), &
!                   & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),16) + correctionsoloSA(irow,icol)
!                   blkval_fs(1,idir1,ipert1,idir2, ipert2,iblok) = real(correction)
!                   blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok) = aimag(correction)
!                end do
!             end do
!          end do
!       end do

! !Phonon-spin part

!       correctionsoloAS = four_pi / ucvol  * matmul(forcesA_project,matmul(InvMMatrix,bornS_project)) 

!       ipert2_red= 0
!       do iat2= mpatpol(1), mpatpol(2)
!          ipert2= natom + 11 + iat2
!          ipert2_red= ipert2_red + 1
!          idir2_red= 0
!          do idir2= 1, 3
!             if (mpdir(idir2)==0) cycle
!             idir2_red= idir2_red + 1
!             icol=idir2_red+(ipert2_red-1)*nmdir
!             do ipert1 = 1, natom
!                do idir1 = 1, 3
!                   irow= (ipert1-1)*3 + idir1
!                   correction = cmplx(blkval_fs(1,idir1,ipert1,idir2, ipert2,iblok), &
!                   & blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok),16)+ correctionsoloAS(irow,icol)
!                   blkval_fs(1,idir1,ipert1,idir2, ipert2,iblok) = real(correction)
!                   blkval_fs(2,idir1,ipert1,idir2,ipert2,iblok) = aimag(correction)
!                end do
!             end do
!          end do
!       end do

!    end subroutine non_analytic_correction_extended
! ! !!***

end module m_ddb_magpen
!!***
