	.def	@feat.00;
	.scl	3;
	.type	0;
	.endef
	.globl	@feat.00
@feat.00 = 0
	.intel_syntax noprefix
	.file	"al.cpp"
	.def	"?f@@YAXPEAMH@Z";
	.scl	2;
	.type	32;
	.endef
	.section	.text,"xr",one_only,"?f@@YAXPEAMH@Z",unique,0
	.globl	"?f@@YAXPEAMH@Z"                # -- Begin function ?f@@YAXPEAMH@Z
	.p2align	4
"?f@@YAXPEAMH@Z":                       # @"?f@@YAXPEAMH@Z"
# %bb.0:
	test	edx, edx
	jle	.LBB0_8
# %bb.1:
	mov	eax, edx
	cmp	edx, 8
	jae	.LBB0_3
# %bb.2:
	xor	edx, edx
	jmp	.LBB0_6
.LBB0_3:
	mov	edx, eax
	and	edx, 2147483640
	mov	r8d, eax
	shr	r8d, 3
	and	r8d, 268435455
	shl	r8, 5
	lea	r9, [rcx + 4*rax]
	add	r9, 16
	xor	r10d, r10d
	.p2align	6
.LBB0_4:                                # =>This Inner Loop Header: Depth=1
	movups	xmm0, xmmword ptr [rcx + r10]
	movups	xmm1, xmmword ptr [rcx + r10 + 16]
	movups	xmm2, xmmword ptr [r9 + r10 - 16]
	movups	xmm3, xmmword ptr [r9 + r10]
	addps	xmm0, xmm0
	addps	xmm0, xmm2
	addps	xmm1, xmm1
	addps	xmm1, xmm3
	movups	xmmword ptr [rcx + r10], xmm0
	movups	xmmword ptr [rcx + r10 + 16], xmm1
	add	r10, 32
	cmp	r8, r10
	jne	.LBB0_4
# %bb.5:
	cmp	edx, eax
	je	.LBB0_8
.LBB0_6:
	lea	r8, [rcx + 4*rax]
	.p2align	6
.LBB0_7:                                # =>This Inner Loop Header: Depth=1
	movss	xmm0, dword ptr [rcx + 4*rdx]   # xmm0 = mem[0],zero,zero,zero
	addss	xmm0, xmm0
	addss	xmm0, dword ptr [r8 + 4*rdx]
	movss	dword ptr [rcx + 4*rdx], xmm0
	inc	rdx
	cmp	rax, rdx
	jne	.LBB0_7
.LBB0_8:
	ret
                                        # -- End function
	.def	"?g@@YAXPEAMH@Z";
	.scl	2;
	.type	32;
	.endef
	.globl	__xmm@3f8000003f8000003f8000003f800000 # -- Begin function ?g@@YAXPEAMH@Z
	.section	.rdata,"dr",discard,__xmm@3f8000003f8000003f8000003f800000
	.p2align	4, 0x0
__xmm@3f8000003f8000003f8000003f800000:
	.long	0x3f800000                      # float 1
	.long	0x3f800000                      # float 1
	.long	0x3f800000                      # float 1
	.long	0x3f800000                      # float 1
	.globl	__real@3f800000
	.section	.rdata,"dr",discard,__real@3f800000
	.p2align	2, 0x0
__real@3f800000:
	.long	0x3f800000                      # float 1
	.section	.text,"xr",one_only,"?g@@YAXPEAMH@Z",unique,1
	.globl	"?g@@YAXPEAMH@Z"
	.p2align	4
"?g@@YAXPEAMH@Z":                       # @"?g@@YAXPEAMH@Z"
# %bb.0:
	test	edx, edx
	jle	.LBB1_8
# %bb.1:
	mov	eax, edx
	cmp	edx, 8
	jae	.LBB1_3
# %bb.2:
	xor	edx, edx
	jmp	.LBB1_6
.LBB1_3:
	mov	edx, eax
	and	edx, 2147483640
	mov	r8d, eax
	shr	r8d, 3
	and	r8d, 268435455
	shl	r8, 5
	xor	r9d, r9d
	movaps	xmm0, xmmword ptr [rip + __xmm@3f8000003f8000003f8000003f800000] # xmm0 = [1.0E+0,1.0E+0,1.0E+0,1.0E+0]
	.p2align	6
.LBB1_4:                                # =>This Inner Loop Header: Depth=1
	movups	xmm1, xmmword ptr [rcx + r9]
	movups	xmm2, xmmword ptr [rcx + r9 + 16]
	addps	xmm1, xmm0
	addps	xmm2, xmm0
	movups	xmmword ptr [rcx + r9], xmm1
	movups	xmmword ptr [rcx + r9 + 16], xmm2
	add	r9, 32
	cmp	r8, r9
	jne	.LBB1_4
# %bb.5:
	cmp	edx, eax
	je	.LBB1_8
.LBB1_6:
	movss	xmm0, dword ptr [rip + __real@3f800000] # xmm0 = [1.0E+0,0.0E+0,0.0E+0,0.0E+0]
	.p2align	6
.LBB1_7:                                # =>This Inner Loop Header: Depth=1
	movss	xmm1, dword ptr [rcx + 4*rdx]   # xmm1 = mem[0],zero,zero,zero
	addss	xmm1, xmm0
	movss	dword ptr [rcx + 4*rdx], xmm1
	inc	rdx
	cmp	rax, rdx
	jne	.LBB1_7
.LBB1_8:
	ret
                                        # -- End function
	.section	.drectve,"yni"
	.ascii	" /DEFAULTLIB:libcmt.lib"
	.ascii	" /DEFAULTLIB:oldnames.lib"
	.section	.debug$S,"dr"
	.p2align	2, 0x0
	.long	4                               # Debug section magic
	.long	241
	.long	.Ltmp1-.Ltmp0                   # Subsection size
.Ltmp0:
	.short	.Ltmp3-.Ltmp2                   # Record length
.Ltmp2:
	.short	4353                            # Record kind: S_OBJNAME
	.long	0                               # Signature
	.byte	0                               # Object name
	.p2align	2, 0x0
.Ltmp3:
	.short	.Ltmp5-.Ltmp4                   # Record length
.Ltmp4:
	.short	4412                            # Record kind: S_COMPILE3
	.long	1                               # Flags and language
	.short	208                             # CPUType
	.short	21                              # Frontend version
	.short	1
	.short	8
	.short	0
	.short	21018                           # Backend version
	.short	0
	.short	0
	.short	0
	.asciz	"clang version 21.1.8"          # Null-terminated compiler version string
	.p2align	2, 0x0
.Ltmp5:
.Ltmp1:
	.p2align	2, 0x0
	.addrsig
	.globl	_fltused
