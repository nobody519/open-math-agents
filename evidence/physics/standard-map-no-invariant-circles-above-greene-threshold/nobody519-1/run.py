#!/usr/bin/env python3
from fractions import Fraction
import base64
import json
import math
import sys
import time
import zlib
import numpy as np
def check(cond,msg):

 if not cond:
  raise RuntimeError(f"Certification check failed: {msg}")
U_ROUNDOFF=2.0**-53
UP_MUL=1.0+2.0**-45
DOWN_MUL=1.0-2.0**-47
SUBNORM_PAD=1e-290
SPLIT=134217729.0
INV6_FL=1.0/6.0
INV24_FL=1.0/24.0
INV120_FL=1.0/120.0
INV6_UP=float(np.nextafter(1.0/6.0,np.inf))
INV24_UP=float(np.nextafter(1.0/24.0,np.inf))
INV120_UP=float(np.nextafter(1.0/120.0,np.inf))
INV720_UP=float(np.nextafter(1.0/720.0,np.inf))
check(Fraction(INV6_UP)>Fraction(1,6),"INV6_UP")
check(Fraction(INV24_UP)>Fraction(1,24),"INV24_UP")
check(Fraction(INV120_UP)>Fraction(1,120),"INV120_UP")
check(Fraction(INV720_UP)>Fraction(1,720),"INV720_UP")
C_SHEAR_NUM=2023400
C_SHEAR_DEN=1<<24
C_SHEAR=C_SHEAR_NUM/C_SHEAR_DEN
check(Fraction(C_SHEAR)==Fraction(C_SHEAR_NUM,C_SHEAR_DEN),"C_SHEAR exact dyadic")
def split_val(a):
 c=SPLIT*a
 ah=c-(c-a)
 return ah,a-ah
def two_sum(a,b):
 s=a+b
 v=s-a
 return s,(a-(s-v))+(b-v)
def two_prod_ps(a,ah,al,b,bh,bl):
 p=a*b
 return p,((ah*bh-p)+ah*bl+al*bh)+al*bl
def dd_add(ah,al,bh,bl):
 sh,sl=two_sum(ah,bh)
 return two_sum(sh,sl+(al+bl))
def dd_sub(ah,al,bh,bl):
 sh,sl=two_sum(ah,-bh)
 return two_sum(sh,sl+(al-bl))
def dd_mul_ps(a,ah,al,a_lo,b,bh,bl,b_lo):
 p,pe=two_prod_ps(a,ah,al,b,bh,bl)
 return two_sum(p,pe+(a*b_lo+a_lo*b))
def build_pi_and_trig_table():

 def atan_bounds(inv_x,pairs):
  x=Fraction(1,inv_x)
  x2=x*x
  term=x
  s=Fraction(0)
  for j in range(2*pairs):
   s=s+term/(2*j+1)if j%2==0 else s-term/(2*j+1)
   term*=x2
  lo=s
  hi=s+term/(4*pairs+1)
  check(lo<hi,"atan_bounds")
  return lo,hi
 a5_lo,a5_hi=atan_bounds(5,28)
 a239_lo,a239_hi=atan_bounds(239,10)
 pi_lo_rat=4*(4*a5_lo-a239_hi)
 pi_hi_rat=4*(4*a5_hi-a239_lo)
 check(pi_lo_rat<pi_hi_rat,"pi bracket order")
 check(pi_hi_rat-pi_lo_rat<Fraction(1,10**40),"pi bracket width")
 def to_dd_checked(r_lo,r_hi,err_pow):
  hi=float(r_lo)
  lo=float(r_lo-Fraction(hi))
  err=max(abs(Fraction(hi)+Fraction(lo)-r_lo),abs(Fraction(hi)+Fraction(lo)-r_hi))
  check(err<Fraction(1,2**err_pow),f"to_dd_checked 2^-{err_pow}")
  return hi,lo
 pi_hi,pi_lo=to_dd_checked(pi_lo_rat,pi_hi_rat,103)
 tpi_hi,tpi_lo=to_dd_checked(pi_lo_rat*2,pi_hi_rat*2,102)
 check(max(abs(Fraction(pi_hi)-pi_lo_rat),abs(Fraction(pi_hi)-pi_hi_rat))<Fraction(1,2**51),"pi_hi")
 check(max(abs(Fraction(tpi_hi)-2*pi_lo_rat),abs(Fraction(tpi_hi)-2*pi_hi_rat))<Fraction(1,2**50),"tpi_hi")
 SHIFT=130
 ONE=1<<SHIFT
 N=32768
 NQ=N//4
 h_lo_r=pi_lo_rat/(N//2)
 h_hi_r=pi_hi_rat/(N//2)
 h_int=int((h_lo_r*ONE).numerator//(h_lo_r*ONE).denominator)
 check(abs(Fraction(h_int,ONE)-h_lo_r)<Fraction(1,2**128),"h_int lo")
 check(abs(Fraction(h_int,ONE)-h_hi_r)<Fraction(1,2**128),"h_int hi")
 def fp_mul(a,b):
  return(a*b)>>SHIFT
 h2=fp_mul(h_int,h_int)
 sh=h_int;term=h_int
 for j in range(1,6):
  term=fp_mul(term,h2)//((2*j)*(2*j+1))
  sh=sh-term if(j%2==1)else sh+term
 ch=ONE;term=ONE
 for j in range(1,6):
  term=fp_mul(term,h2)//((2*j-1)*(2*j))
  ch=ch-term if(j%2==1)else ch+term
 s_q=[0]*(NQ+1);c_q=[0]*(NQ+1)
 s_q[0]=0;c_q[0]=ONE
 sk,ck=0,ONE
 for k in range(1,NQ+1):
  sk,ck=fp_mul(sk,ch)+fp_mul(ck,sh),fp_mul(ck,ch)-fp_mul(sk,sh)
  s_q[k]=sk;c_q[k]=ck
 check(abs(s_q[NQ]-ONE)<(1<<(SHIFT-112)),"s_q[NQ] closure")
 check(abs(c_q[NQ])<(1<<(SHIFT-112)),"c_q[NQ] closure")
 inv_one=2.0**-SHIFT
 ah_arr=np.empty(N+1);al_arr=np.empty(N+1)
 sh_arr=np.empty(N+1);sl_arr=np.empty(N+1)
 ch_arr=np.empty(N+1);cl_arr=np.empty(N+1)
 def int_to_dd(val_int):
  hi=float(val_int)*inv_one
  hi_num,hi_den=hi.as_integer_ratio()
  rem_int=val_int-(hi_num<<SHIFT)//hi_den
  lo=float(rem_int)*inv_one
  return hi,lo
 for k in range(N+1):
  ah_arr[k],al_arr[k]=int_to_dd(k*h_int)
  quad=(k//NQ)&3;rem=k%NQ
  if quad==0:sv,cv=s_q[rem],c_q[rem]
  elif quad==1:sv,cv=c_q[rem],-s_q[rem]
  elif quad==2:sv,cv=-s_q[rem],-c_q[rem]
  else:sv,cv=-c_q[rem],s_q[rem]
  sh_arr[k],sl_arr[k]=int_to_dd(sv)
  ch_arr[k],cl_arr[k]=int_to_dd(cv)
 s2h,s2l=dd_mul_ps(sh_arr,*split_val(sh_arr),sl_arr,sh_arr,*split_val(sh_arr),sl_arr)
 c2h,c2l=dd_mul_ps(ch_arr,*split_val(ch_arr),cl_arr,ch_arr,*split_val(ch_arr),cl_arr)
 u_h,u_l=dd_add(s2h,s2l,c2h,c2l)
 check(bool(np.all(np.abs((u_h-1.0)+u_l)<1e-29)),"trig table unitarity")
 sh_hi,sh_lo=split_val(sh_arr)
 ch_hi,ch_lo=split_val(ch_arr)
 inv_h=float(Fraction(N)/(2*pi_lo_rat))
 return(pi_lo_rat,pi_hi_rat,pi_hi,pi_lo,tpi_hi,tpi_lo,inv_h,ah_arr,al_arr,sh_arr,sl_arr,ch_arr,cl_arr,sh_hi,sh_lo,ch_hi,ch_lo)
(PI_LO_RAT,PI_HI_RAT,PI_HI,PI_LO,TPI_HI,TPI_LO,INV_H,TAB_AH,TAB_AL,TAB_SH,TAB_SL,TAB_CH,TAB_CL,TAB_SH_H,TAB_SH_L,TAB_CH_H,TAB_CH_L)=build_pi_and_trig_table()
TPI_HH,TPI_HL=split_val(TPI_HI)
TPI_LH,TPI_LL=split_val(TPI_LO)
AH_LIST=TAB_AH.tolist()
AL_LIST=TAB_AL.tolist()
sin_hi_list=TAB_SH.tolist()
sin_lo_list=TAB_SL.tolist()
cos_hi_list=TAB_CH.tolist()
cos_lo_list=TAB_CL.tolist()
sin_hh_list=TAB_SH_H.tolist()
sin_hl_list=TAB_SH_L.tolist()
cos_hh_list=TAB_CH_H.tolist()
cos_hl_list=TAB_CH_L.tolist()
TRIG_F64_ERR=2e-15
TRIG_DD_ERR=1e-27
def trig_center_f64(t0):
 idx=np.rint(t0*INV_H).astype(np.int64)
 if np.any((idx<0)|(idx>32768)):
  raise RuntimeError("trig_center_f64 index out of certified range.")
 r=t0-TAB_AH[idx]
 if np.any(np.abs(r)>0.00012):
  raise RuntimeError("trig_center_f64 reduced angle out of certified range.")
 r2=r*r
 sr=r*(1.0-INV6_FL*r2)
 omc=0.5*r2
 sah=TAB_SH[idx];cah=TAB_CH[idx]
 return sah+(cah*sr-sah*omc),cah-(sah*sr+cah*omc)
def trig_center_dd(th,tl):
 idx=np.rint(th*INV_H).astype(np.int64)
 if np.any((idx<0)|(idx>32768)):
  raise RuntimeError("trig_center_dd index out of certified range.")
 ah=TAB_AH[idx];al=TAB_AL[idx]
 sah=TAB_SH[idx];sal=TAB_SL[idx]
 cah=TAB_CH[idx];cal=TAB_CL[idx]
 sah_h=TAB_SH_H[idx];sah_l=TAB_SH_L[idx]
 cah_h=TAB_CH_H[idx];cah_l=TAB_CH_L[idx]
 rh,rl=dd_sub(th,tl,ah,al)
 if np.any((np.abs(rh)>0.00012)|(np.abs(rl)>1e-19)):
  raise RuntimeError("trig_center_dd reduced angle out of certified range.")
 rh_h,rh_l=split_val(rh)
 r2h,r2l=two_prod_ps(rh,rh_h,rh_l,rh,rh_h,rh_l)
 r2l=r2l+2.0*rh*rl
 sr_h=rh
 sr_l=rl+rh*r2h*(-INV6_FL+r2h*INV120_FL)
 omc_h=0.5*r2h
 omc_l=0.5*r2l+r2h*r2h*(-INV24_FL+r2h*(1.0/720.0))
 omc_hh,omc_hl=split_val(omc_h)
 t1h,t1l=two_prod_ps(cah,cah_h,cah_l,sr_h,rh_h,rh_l);t1l=t1l+cah*sr_l+cal*sr_h
 t2h,t2l=two_prod_ps(sah,sah_h,sah_l,omc_h,omc_hh,omc_hl);t2l=t2l+sah*omc_l+sal*omc_h
 ds_h,ds_l=dd_sub(t1h,t1l,t2h,t2l)
 sh,sl=dd_add(sah,sal,ds_h,ds_l)
 t3h,t3l=two_prod_ps(sah,sah_h,sah_l,sr_h,rh_h,rh_l);t3l=t3l+sah*sr_l+sal*sr_h
 t4h,t4l=two_prod_ps(cah,cah_h,cah_l,omc_h,omc_hh,omc_hl);t4l=t4l+cah*omc_l+cal*omc_h
 dc_h,dc_l=dd_add(t3h,t3l,t4h,t4l)
 ch,cl=dd_sub(cah,cal,dc_h,dc_l)
 return sh,sl,ch,cl
def verify_trig_startup():
 pts=np.array([0.0,9.5e-5,0.3,1.2,2.5,PI_HI,4.7,6.283])
 sh_,sl_,ch_,cl_=trig_center_dd(pts,np.zeros_like(pts))
 s64,c64=trig_center_f64(pts)
 for i,x in enumerate(pts):
  xr=Fraction(float(x))
  s_r=Fraction(0);c_r=Fraction(0)
  po=xr;pe=Fraction(1);x2=xr*xr
  for j in range(45):
   sg=1 if j%2==0 else-1
   s_r+=sg*po/math.factorial(2*j+1)
   c_r+=sg*pe/math.factorial(2*j)
   po*=x2;pe*=x2
  es_dd=abs(Fraction(float(sh_[i]))+Fraction(float(sl_[i]))-s_r)
  ec_dd=abs(Fraction(float(ch_[i]))+Fraction(float(cl_[i]))-c_r)
  es_64=abs(Fraction(float(s64[i]))-s_r)
  ec_64=abs(Fraction(float(c64[i]))-c_r)
  check(es_dd<Fraction(1,10**27)and ec_dd<Fraction(1,10**27),f"trig_dd verify idx={i}")
  check(es_64<Fraction(2,10**15)and ec_64<Fraction(2,10**15),f"trig_f64 verify idx={i}")
def exact_rect_area(kl,kh,pl,ph):

 area=Fraction(0)
 for a,b,c,d in zip(kl.tolist(),kh.tolist(),pl.tolist(),ph.tolist()):
  check(b>a and d>c,"non-degenerate box")
  area+=(Fraction(b)-Fraction(a))*(Fraction(d)-Fraction(c))
 return area
def certify_tm1_region(k_min_fl,k_max_fl,pt_lo_fl,pt_hi_fl,k_ref,c0=C_SHEAR,init_k=4,init_p=1024,max_iter=500):
 t_start=time.time()
 k_edges=np.linspace(k_min_fl,k_max_fl,init_k+1);k_edges[0],k_edges[-1]=k_min_fl,k_max_fl
 p_edges=np.linspace(pt_lo_fl,pt_hi_fl,init_p+1);p_edges[0],p_edges[-1]=pt_lo_fl,pt_hi_fl
 check(bool(np.all(k_edges[1:]>k_edges[:-1]))and bool(np.all(p_edges[1:]>p_edges[:-1])),"TM1 edges")
 stack=[(np.repeat(k_edges[:-1],init_p),np.repeat(k_edges[1:],init_p),np.tile(p_edges[:-1],init_k),np.tile(p_edges[1:],init_k),0)]
 total_boxes=0;max_depth=0;max_k_used=0
 while stack:
  kl,kh,pl,ph,depth=stack.pop()
  n=len(kl)
  if n==0:continue
  if depth>max_depth:max_depth=depth
  total_boxes+=n
  k0=0.5*(kl+kh);dk=np.nextafter(np.maximum(k0-kl,kh-k0),np.inf)
  pt0=0.5*(pl+ph);dpt=np.nextafter(np.maximum(pt0-pl,ph-pt0),np.inf)
  p0=pt0+c0*(k0-k_ref);pk=c0*dk;pp=dpt.copy()
  t0=np.full(n,PI_HI);tk=np.zeros(n);tp=np.zeros(n)
  q1=np.ones(n);q2=np.zeros(n);r1=np.full(n,2.0**-50)
  r2=8.0*U_ROUNDOFF*(np.abs(pt0)+abs(c0)*(np.abs(k0)+abs(k_ref)+dk))+2.0**-50
  vt0=np.ones(n);vtk=np.zeros(n);vtp=np.zeros(n)
  vp0=0.5*k0;vpk=0.5*dk;vpp=np.zeros(n)
  vq1=np.ones(n);vq2=np.zeros(n);vr1=np.full(n,2.0**-52);vr2=np.full(n,2.0**-52)
  max_tk=np.zeros(n);max_tp=np.zeros(n);cur_idx=np.arange(n);undec=[]
  for step in range(max_iter):
   s0,c0_t=trig_center_f64(t0)
   tr=(np.abs(q1)*r1+np.abs(q2)*r2)*UP_MUL+SUBNORM_PAD
   rad_t=(np.abs(tk)+np.abs(tp)+tr)*UP_MUL+SUBNORM_PAD
   q_sc=(TRIG_F64_ERR*(1.0+rad_t)+0.5*rad_t*rad_t)*UP_MUL+SUBNORM_PAD
   kc0=k0*c0_t;ks0=k0*s0;kck=c0_t*dk-ks0*tk;kcp=-ks0*tp
   kc_fl_err=16.0*U_ROUNDOFF*(np.abs(kc0)+np.abs(c0_t)*dk+np.abs(ks0)*(np.abs(tk)+np.abs(tp)))+SUBNORM_PAD
   kcr=(np.abs(ks0)*tr+np.abs(k0)*q_sc+dk*(np.abs(s0)*rad_t+q_sc)+kc_fl_err)*UP_MUL+SUBNORM_PAD
   vtr=(np.abs(vq1)*vr1+np.abs(vq2)*vr2)*UP_MUL+SUBNORM_PAD
   rad_vt=(np.abs(vtk)+np.abs(vtp)+vtr)*UP_MUL+SUBNORM_PAD
   rad_kc=(np.abs(kck)+np.abs(kcp)+kcr)*UP_MUL+SUBNORM_PAD
   vp0_n=vp0+kc0*vt0;vpk_n=vpk+kc0*vtk+vt0*kck;vpp_n=vpp+kc0*vtp+vt0*kcp
   vt0_n=vt0+vp0_n;vtk_n=vtk+vpk_n;vtp_n=vtp+vpp_n
   vp_fl_err=16.0*U_ROUNDOFF*(np.abs(vp0)+np.abs(kc0*vt0)+np.abs(vpk)+np.abs(kc0*vtk)+np.abs(vt0*kck)+np.abs(vpp)+np.abs(kc0*vtp)+np.abs(vt0*kcp))+SUBNORM_PAD
   vt_fl_err=4.0*U_ROUNDOFF*(np.abs(vt0)+np.abs(vp0_n)+np.abs(vtk)+np.abs(vpk_n)+np.abs(vtp)+np.abs(vpp_n))+SUBNORM_PAD
   q_vp=(np.abs(vt0)*kcr+rad_kc*rad_vt+vp_fl_err)*UP_MUL+SUBNORM_PAD
   q_vt=vt_fl_err*UP_MUL+SUBNORM_PAD
   one_p_kc=1.0+kc0
   u1x=(one_p_kc*vq1+vq2)*vr1;u1y=(kc0*vq1+vq2)*vr1;u2x=(-one_p_kc*vq2+vq1)*vr2;u2y=(-kc0*vq2+vq1)*vr2
   dt_v_err=24.0*U_ROUNDOFF*(np.abs(one_p_kc)+1.0)*(vr1+vr2)+SUBNORM_PAD
   dot_v_err=4.0*U_ROUNDOFF*(np.abs(u1x)+np.abs(u1y)+np.abs(u2x)+np.abs(u2y))+SUBNORM_PAD
   n1_sq=u1x*u1x+u1y*u1y;n2_sq=u2x*u2x+u2y*u2y;use1=(n1_sq>=n2_sq)&(n1_sq>0.0);use2=(~use1)&(n2_sq>0.0)
   ux=np.where(use1,u1x,np.where(use2,u2x,one_p_kc));uy=np.where(use1,u1y,np.where(use2,u2y,kc0))
   inv_n=1.0/np.sqrt(ux*ux+uy*uy);nq1=ux*inv_n;nq2=uy*inv_n;sv_lo=(nq1*nq1+nq2*nq2)*DOWN_MUL;nq_l1=np.abs(nq1)+np.abs(nq2)
   vr1=((np.abs(nq1*u1x+nq2*u1y)+np.abs(nq1*u2x+nq2*u2y)+np.abs(nq1+nq2)*q_vp+np.abs(nq1)*q_vt+nq_l1*(dt_v_err+dot_v_err))/sv_lo)*UP_MUL+SUBNORM_PAD
   vr2=((np.abs(-nq2*u1x+nq1*u1y)+np.abs(-nq2*u2x+nq1*u2y)+np.abs(-nq2+nq1)*q_vp+np.abs(nq2)*q_vt+nq_l1*(dt_v_err+dot_v_err))/sv_lo)*UP_MUL+SUBNORM_PAD
   vq1,vq2=nq1,nq2;vt0,vtk,vtp=vt0_n,vtk_n,vtp_n;vp0,vpk,vpp=vp0_n,vpk_n,vpp_n
   vtr_n=(np.abs(vq1)*vr1+np.abs(vq2)*vr2)*UP_MUL+SUBNORM_PAD;rad_vt_n=(np.abs(vtk)+np.abs(vtp)+vtr_n)*UP_MUL+SUBNORM_PAD
   vt_hi=np.nextafter(vt0+rad_vt_n,np.inf)
   bad_v=(~np.isfinite(vt_hi))|(~np.isfinite(sv_lo))|(sv_lo<=0.5)
   killed=(~bad_v)&(vt_hi<=0.0);indet=(~killed)&(bad_v|(rad_t>0.25)|(vtr_n>1e6))
   if bool(np.any(killed))and(step+1)>max_k_used:max_k_used=step+1
   if bool(np.any(indet)):undec.append((cur_idx[indet],max_tk[indet],max_tp[indet]))
   if bool(np.any(killed))or bool(np.any(indet)):
    keep=(~killed)&(~indet)
    if not np.any(keep):break
    cur_idx=cur_idx[keep];k0,dk=k0[keep],dk[keep];p0,pk,pp=p0[keep],pk[keep],pp[keep];t0,tk,tp=t0[keep],tk[keep],tp[keep]
    q1,q2,r1,r2=q1[keep],q2[keep],r1[keep],r2[keep];vt0,vtk,vtp=vt0[keep],vtk[keep],vtp[keep];vp0,vpk,vpp=vp0[keep],vpk[keep],vpp[keep]
    vq1,vq2,vr1,vr2=vq1[keep],vq2[keep],vr1[keep],vr2[keep];s0,c0_t,kc0=s0[keep],c0_t[keep],kc0[keep]
    rad_t,q_sc=rad_t[keep],q_sc[keep];max_tk,max_tp=max_tk[keep],max_tp[keep]
   big=np.maximum(np.abs(vt0),np.abs(vp0))>1e6
   if np.any(big):
    inv_s=np.where(big,2.0**-20,1.0);vt0*=inv_s;vtk*=inv_s;vtp*=inv_s;vp0*=inv_s;vpk*=inv_s;vpp*=inv_s;vr1*=inv_s;vr2*=inv_s
   p0_n=p0+k0*s0;pk_n=pk+s0*dk+kc0*tk;pp_n=pp+kc0*tp
   t0_raw=t0+p0_n;tk_n=tk+pk_n;tp_n=tp+pp_n
   q_wrap=np.floor(t0_raw/TPI_HI);t0_n=t0_raw-q_wrap*TPI_HI
   neg_w=t0_n<0.0
   if np.any(neg_w):t0_n=np.where(neg_w,t0_n+TPI_HI,t0_n)
   pos_w=t0_n>TPI_HI
   if np.any(pos_w):t0_n=np.where(pos_w,t0_n-TPI_HI,t0_n)
   p_fl_err=16.0*U_ROUNDOFF*(np.abs(p0)+np.abs(k0*s0)+np.abs(pk)+np.abs(s0*dk)+np.abs(kc0*tk)+np.abs(pp)+np.abs(kc0*tp))+SUBNORM_PAD
   t_fl_err=4.0*U_ROUNDOFF*(np.abs(t0)+np.abs(p0_n)+np.abs(tk)+np.abs(pk_n)+np.abs(tp)+np.abs(pp_n)+np.abs(t0_raw))+(np.abs(q_wrap)+2.0)*2.0**-48+SUBNORM_PAD
   q_p=(np.abs(k0)*q_sc+dk*(np.abs(c0_t)*rad_t+q_sc)+p_fl_err)*UP_MUL+SUBNORM_PAD;q_t=t_fl_err*UP_MUL+SUBNORM_PAD
   one_p_kc=1.0+kc0;w1x=(one_p_kc*q1+q2)*r1;w1y=(kc0*q1+q2)*r1;w2x=(-one_p_kc*q2+q1)*r2;w2y=(-kc0*q2+q1)*r2
   dt_o_err=24.0*U_ROUNDOFF*(np.abs(one_p_kc)+1.0)*(r1+r2)+SUBNORM_PAD;dot_o_err=4.0*U_ROUNDOFF*(np.abs(w1x)+np.abs(w1y)+np.abs(w2x)+np.abs(w2y))+SUBNORM_PAD
   m1_sq=w1x*w1x+w1y*w1y;m2_sq=w2x*w2x+w2y*w2y;u1=(m1_sq>=m2_sq)&(m1_sq>0.0);u2=(~u1)&(m2_sq>0.0)
   wx=np.where(u1,w1x,np.where(u2,w2x,one_p_kc));wy=np.where(u1,w1y,np.where(u2,w2y,kc0))
   inv_m=1.0/np.sqrt(wx*wx+wy*wy);mq1=wx*inv_m;mq2=wy*inv_m;so_lo=(mq1*mq1+mq2*mq2)*DOWN_MUL
   if np.any(~np.isfinite(so_lo))or np.any(so_lo<=0.5):undec.append((cur_idx,max_tk,max_tp));break
   mq_l1=np.abs(mq1)+np.abs(mq2)
   r1=((np.abs(mq1*w1x+mq2*w1y)+np.abs(mq1*w2x+mq2*w2y)+np.abs(mq1+mq2)*q_p+np.abs(mq1)*q_t+mq_l1*(dt_o_err+dot_o_err))/so_lo)*UP_MUL+SUBNORM_PAD
   r2=((np.abs(-mq2*w1x+mq1*w1y)+np.abs(-mq2*w2x+mq1*w2y)+np.abs(-mq2+mq1)*q_p+np.abs(mq2)*q_t+mq_l1*(dt_o_err+dot_o_err))/so_lo)*UP_MUL+SUBNORM_PAD
   q1,q2=mq1,mq2;p0,pk,pp=p0_n,pk_n,pp_n;t0,tk,tp=t0_n,tk_n,tp_n
   max_tk=np.maximum(max_tk,np.abs(tk));max_tp=np.maximum(max_tp,np.abs(tp))
  else:
   undec.append((cur_idx,max_tk,max_tp))
  if not undec:continue
  rem=np.concatenate([x[0]for x in undec]);sk=np.concatenate([x[1]for x in undec]);sp=np.concatenate([x[2]for x in undec])
  rkl,rkh,rpl,rph=kl[rem],kh[rem],pl[rem],ph[rem]
  split_k=np.where((sk==0.0)&(sp==0.0),(rkh-rkl)>=(rph-rpl),sk>=sp)
  c_kl,c_kh,c_pl,c_ph=[],[],[],[]
  if np.any(split_k):
   km=0.5*(rkl[split_k]+rkh[split_k])
   if np.any((km<=rkl[split_k])|(km>=rkh[split_k])):raise RuntimeError("K underflow")
   c_kl.extend([rkl[split_k],km]);c_kh.extend([km,rkh[split_k]]);c_pl.extend([rpl[split_k],rpl[split_k]]);c_ph.extend([rph[split_k],rph[split_k]])
  if np.any(~split_k):
   pm=0.5*(rpl[~split_k]+rph[~split_k])
   if np.any((pm<=rpl[~split_k])|(pm>=rph[~split_k])):raise RuntimeError("p underflow")
   c_kl.extend([rkl[~split_k],rkl[~split_k]]);c_kh.extend([rkh[~split_k],rkh[~split_k]]);c_pl.extend([rpl[~split_k],pm]);c_ph.extend([pm,rph[~split_k]])
  nkl,nkh,npl,nph=np.concatenate(c_kl),np.concatenate(c_kh),np.concatenate(c_pl),np.concatenate(c_ph)
  for i in range(0,len(nkl),32768):
   stack.append((nkl[i:i+32768],nkh[i:i+32768],npl[i:i+32768],nph[i:i+32768],depth+1))
 print(f"Stage-1 TM1 pt=[{pt_lo_fl:.4f}, {pt_hi_fl:.4f}]: boxes={total_boxes}, max_d={max_depth}, max_k={max_k_used}, time={time.time()-t_start:.2f}s",file=sys.stderr,flush=True)
 return total_boxes
def certify_f64_tm2_bfs(kl_in,kh_in,pl_in,ph_in,k_ref,c0=C_SHEAR,max_iter=2500,batch_size=16384,label="TM2"):
 t_start=time.time()
 cur_kl,cur_kh,cur_pl,cur_ph=kl_in,kh_in,pl_in,ph_in
 total_boxes=0;max_k_used=0;depth=0
 while len(cur_kl)>0:
  n_lvl=len(cur_kl);total_boxes+=n_lvl
  next_kl,next_kh,next_pl,next_ph=[],[],[],[]
  for b0 in range(0,n_lvl,batch_size):
   kl=cur_kl[b0:b0+batch_size];kh=cur_kh[b0:b0+batch_size];pl=cur_pl[b0:b0+batch_size];ph=cur_ph[b0:b0+batch_size]
   n=len(kl)
   k0=0.5*(kl+kh);dk=np.nextafter(np.maximum(k0-kl,kh-k0),np.inf)
   pt0=0.5*(pl+ph);dpt=np.nextafter(np.maximum(pt0-pl,ph-pt0),np.inf)
   p0=pt0+c0*(k0-k_ref);p1=c0*dk;p2=dpt.copy();p3=np.zeros(n);p4=np.zeros(n);p5=np.zeros(n)
   t0=np.full(n,PI_HI);t1=np.zeros(n);t2=np.zeros(n);t3=np.zeros(n);t4=np.zeros(n);t5=np.zeros(n)
   q1=np.ones(n);q2=np.zeros(n);r1=np.full(n,2.0**-50)
   r2=8.0*U_ROUNDOFF*(np.abs(pt0)+abs(c0)*(np.abs(k0)+abs(k_ref)+dk))+2.0**-50
   vt0=np.ones(n);vt1=np.zeros(n);vt2=np.zeros(n);vt3=np.zeros(n);vt4=np.zeros(n);vt5=np.zeros(n)
   vp0=0.5*k0;vp1=0.5*dk;vp2=np.zeros(n);vp3=np.zeros(n);vp4=np.zeros(n);vp5=np.zeros(n)
   vq1=np.ones(n);vq2=np.zeros(n);vr1=np.full(n,2.0**-52);vr2=np.full(n,2.0**-52)
   max_sk=np.zeros(n);max_sp=np.zeros(n);cur_idx=np.arange(n);undec=[]
   for step in range(max_iter):
    s0,c0_t=trig_center_f64(t0)
    tr=(np.abs(q1)*r1+np.abs(q2)*r2)*UP_MUL+SUBNORM_PAD
    d_lin=(np.abs(t1)+np.abs(t2))*UP_MUL;d_quad=(np.abs(t3)+np.abs(t4)+np.abs(t5))*UP_MUL
    rad_t=(d_lin+d_quad+tr)*UP_MUL+SUBNORM_PAD
    dq_tr=d_quad+tr;d2_rem=(2.0*d_lin*dq_tr+dq_tr*dq_tr)*UP_MUL+SUBNORM_PAD
    rt2=rad_t*rad_t;rem_trig=(TRIG_F64_ERR*(1.0+rad_t+0.5*rt2)+INV6_UP*rt2*rad_t)*UP_MUL+SUBNORM_PAD
    t1t1=t1*t1;t1t2=t1*t2;t2t2=t2*t2
    ct1=-s0*t1;ct2=-s0*t2;ct3=-s0*t3-0.5*c0_t*t1t1;ct4=-s0*t4-c0_t*t1t2;ct5=-s0*t5-0.5*c0_t*t2t2
    poly_scale=1.0+d_lin+d_quad+d_lin*d_lin
    cos_rem=(np.abs(s0)*tr+0.5*np.abs(c0_t)*d2_rem+rem_trig+16.0*U_ROUNDOFF*poly_scale+SUBNORM_PAD)*UP_MUL+SUBNORM_PAD
    kc0=k0*c0_t;kc1=k0*ct1+dk*c0_t;kc2=k0*ct2;kc3=k0*ct3+dk*ct1;kc4=k0*ct4+dk*ct2;kc5=k0*ct5
    kc_ho=dk*(np.abs(ct3)+np.abs(ct4)+np.abs(ct5))
    kc_rem=(kc_ho+(k0+dk)*cos_rem+16.0*U_ROUNDOFF*(k0+dk)*poly_scale+SUBNORM_PAD)*UP_MUL+SUBNORM_PAD
    pr0=kc0*vt0;pr1=kc0*vt1+kc1*vt0;pr2=kc0*vt2+kc2*vt0
    pr3=kc0*vt3+kc1*vt1+kc3*vt0;pr4=kc0*vt4+kc1*vt2+kc2*vt1+kc4*vt0;pr5=kc0*vt5+kc2*vt2+kc5*vt0
    kcL=np.abs(kc1)+np.abs(kc2);kcQ=np.abs(kc3)+np.abs(kc4)+np.abs(kc5)
    vtL=np.abs(vt1)+np.abs(vt2);vtQ=np.abs(vt3)+np.abs(vt4)+np.abs(vt5)
    prod_ho=(kcL*vtQ+kcQ*vtL+kcQ*vtQ)*UP_MUL
    vtr=(np.abs(vq1)*vr1+np.abs(vq2)*vr2)*UP_MUL+SUBNORM_PAD
    vt_tot=(np.abs(vt0)+vtL+vtQ)*UP_MUL+SUBNORM_PAD;kc_tot_d=(kcL+kcQ+kc_rem)*UP_MUL+SUBNORM_PAD
    vp0_n=vp0+pr0;vp1_n=vp1+pr1;vp2_n=vp2+pr2;vp3_n=vp3+pr3;vp4_n=vp4+pr4;vp5_n=vp5+pr5
    vt0_n=vt0+vp0_n;vt1_n=vt1+vp1_n;vt2_n=vt2+vp2_n;vt3_n=vt3+vp3_n;vt4_n=vt4+vp4_n;vt5_n=vt5+vp5_n
    vp_fl=32.0*U_ROUNDOFF*(np.abs(vp0)+np.abs(vp1)+np.abs(vp2)+np.abs(vp3)+np.abs(vp4)+np.abs(vp5)+(np.abs(kc0)+kcL+kcQ)*vt_tot)+SUBNORM_PAD
    vt_fl=8.0*U_ROUNDOFF*(vt_tot+np.abs(vp0_n)+np.abs(vp1_n)+np.abs(vp2_n)+np.abs(vp3_n)+np.abs(vp4_n)+np.abs(vp5_n))+SUBNORM_PAD
    q_vp=(prod_ho+kc_tot_d*vtr+kc_rem*vt_tot+vp_fl)*UP_MUL+SUBNORM_PAD;q_vt=vt_fl*UP_MUL+SUBNORM_PAD
    one_p_kc=1.0+kc0;u1x=(one_p_kc*vq1+vq2)*vr1;u1y=(kc0*vq1+vq2)*vr1;u2x=(-one_p_kc*vq2+vq1)*vr2;u2y=(-kc0*vq2+vq1)*vr2
    dt_v_err=24.0*U_ROUNDOFF*(np.abs(one_p_kc)+1.0)*(vr1+vr2)+SUBNORM_PAD;dot_v_err=4.0*U_ROUNDOFF*(np.abs(u1x)+np.abs(u1y)+np.abs(u2x)+np.abs(u2y))+SUBNORM_PAD
    n1_sq=u1x*u1x+u1y*u1y;n2_sq=u2x*u2x+u2y*u2y;use1=(n1_sq>=n2_sq)&(n1_sq>0.0);use2=(~use1)&(n2_sq>0.0)
    ux=np.where(use1,u1x,np.where(use2,u2x,one_p_kc));uy=np.where(use1,u1y,np.where(use2,u2y,kc0))
    inv_n=1.0/np.sqrt(ux*ux+uy*uy);nq1=ux*inv_n;nq2=uy*inv_n;sv_lo=(nq1*nq1+nq2*nq2)*DOWN_MUL;nq_l1=np.abs(nq1)+np.abs(nq2)
    vr1=((np.abs(nq1*u1x+nq2*u1y)+np.abs(nq1*u2x+nq2*u2y)+np.abs(nq1+nq2)*q_vp+np.abs(nq1)*q_vt+nq_l1*(dt_v_err+dot_v_err))/sv_lo)*UP_MUL+SUBNORM_PAD
    vr2=((np.abs(-nq2*u1x+nq1*u1y)+np.abs(-nq2*u2x+nq1*u2y)+np.abs(-nq2+nq1)*q_vp+np.abs(nq2)*q_vt+nq_l1*(dt_v_err+dot_v_err))/sv_lo)*UP_MUL+SUBNORM_PAD
    vq1,vq2=nq1,nq2;vt0,vt1,vt2,vt3,vt4,vt5=vt0_n,vt1_n,vt2_n,vt3_n,vt4_n,vt5_n;vp0,vp1,vp2,vp3,vp4,vp5=vp0_n,vp1_n,vp2_n,vp3_n,vp4_n,vp5_n
    vtr_n=(np.abs(vq1)*vr1+np.abs(vq2)*vr2)*UP_MUL+SUBNORM_PAD;rad_vt_n=(np.abs(vt1)+np.abs(vt2)+np.abs(vt3)+np.abs(vt4)+np.abs(vt5)+vtr_n)*UP_MUL+SUBNORM_PAD
    vt_hi=np.nextafter(vt0+rad_vt_n,np.inf)
    bad_v=(~np.isfinite(vt_hi))|(~np.isfinite(sv_lo))|(sv_lo<=0.5)
    killed=(~bad_v)&(vt_hi<=0.0);indet=(~killed)&(bad_v|(rad_t>0.25)|(vtr_n>1e6))
    if bool(np.any(killed))and(step+1)>max_k_used:max_k_used=step+1
    if bool(np.any(indet)):undec.append((cur_idx[indet],max_sk[indet],max_sp[indet]))
    if bool(np.any(killed))or bool(np.any(indet)):
     keep=(~killed)&(~indet)
     if not np.any(keep):break
     cur_idx=cur_idx[keep];k0,dk=k0[keep],dk[keep]
     p0,p1,p2,p3,p4,p5=p0[keep],p1[keep],p2[keep],p3[keep],p4[keep],p5[keep]
     t0,t1,t2,t3,t4,t5=t0[keep],t1[keep],t2[keep],t3[keep],t4[keep],t5[keep];t1t1,t1t2,t2t2=t1t1[keep],t1t2[keep],t2t2[keep]
     q1,q2,r1,r2=q1[keep],q2[keep],r1[keep],r2[keep];vt0,vt1,vt2,vt3,vt4,vt5=vt0[keep],vt1[keep],vt2[keep],vt3[keep],vt4[keep],vt5[keep]
     vp0,vp1,vp2,vp3,vp4,vp5=vp0[keep],vp1[keep],vp2[keep],vp3[keep],vp4[keep],vp5[keep];vq1,vq2,vr1,vr2=vq1[keep],vq2[keep],vr1[keep],vr2[keep]
     s0,c0_t,kc0=s0[keep],c0_t[keep],kc0[keep];tr,poly_scale,d2_rem,rem_trig=tr[keep],poly_scale[keep],d2_rem[keep],rem_trig[keep]
     max_sk,max_sp=max_sk[keep],max_sp[keep]
    big=np.maximum(np.abs(vt0),np.abs(vp0))>1e6
    if np.any(big):
     inv_s=np.where(big,2.0**-20,1.0)
     vt0*=inv_s;vt1*=inv_s;vt2*=inv_s;vt3*=inv_s;vt4*=inv_s;vt5*=inv_s;vp0*=inv_s;vp1*=inv_s;vp2*=inv_s;vp3*=inv_s;vp4*=inv_s;vp5*=inv_s;vr1*=inv_s;vr2*=inv_s
    st1=c0_t*t1;st2=c0_t*t2;st3=c0_t*t3-0.5*s0*t1t1;st4=c0_t*t4-s0*t1t2;st5=c0_t*t5-0.5*s0*t2t2
    sin_rem_nl=(0.5*np.abs(s0)*d2_rem+rem_trig+16.0*U_ROUNDOFF*poly_scale+SUBNORM_PAD)*UP_MUL+SUBNORM_PAD
    ks0=k0*s0;ks1=k0*st1+dk*s0;ks2=k0*st2;ks3=k0*st3+dk*st1;ks4=k0*st4+dk*st2;ks5=k0*st5
    ks_ho=dk*(np.abs(st3)+np.abs(st4)+np.abs(st5))
    p0_n=p0+ks0;p1_n=p1+ks1;p2_n=p2+ks2;p3_n=p3+ks3;p4_n=p4+ks4;p5_n=p5+ks5
    t0_raw=t0+p0_n;t1_n=t1+p1_n;t2_n=t2+p2_n;t3_n=t3+p3_n;t4_n=t4+p4_n;t5_n=t5+p5_n
    q_wrap=np.floor(t0_raw/TPI_HI);t0_n=t0_raw-q_wrap*TPI_HI
    neg_w=t0_n<0.0
    if np.any(neg_w):t0_n=np.where(neg_w,t0_n+TPI_HI,t0_n)
    pos_w=t0_n>TPI_HI
    if np.any(pos_w):t0_n=np.where(pos_w,t0_n-TPI_HI,t0_n)
    p_fl=32.0*U_ROUNDOFF*(np.abs(p0)+np.abs(p1)+np.abs(p2)+np.abs(p3)+np.abs(p4)+np.abs(p5)+(k0+dk)*poly_scale)+SUBNORM_PAD
    t_fl=8.0*U_ROUNDOFF*(np.abs(t0)+np.abs(t1)+np.abs(t2)+np.abs(t3)+np.abs(t4)+np.abs(t5)+np.abs(p0_n)+np.abs(p1_n)+np.abs(p2_n)+np.abs(p3_n)+np.abs(p4_n)+np.abs(p5_n)+np.abs(t0_raw))+(np.abs(q_wrap)+2.0)*2.0**-48+SUBNORM_PAD
    q_p=(ks_ho+dk*np.abs(c0_t)*tr+(k0+dk)*sin_rem_nl+p_fl)*UP_MUL+SUBNORM_PAD;q_t=t_fl*UP_MUL+SUBNORM_PAD
    one_p_kc=1.0+kc0;w1x=(one_p_kc*q1+q2)*r1;w1y=(kc0*q1+q2)*r1;w2x=(-one_p_kc*q2+q1)*r2;w2y=(-kc0*q2+q1)*r2
    dt_o_err=24.0*U_ROUNDOFF*(np.abs(one_p_kc)+1.0)*(r1+r2)+SUBNORM_PAD;dot_o_err=4.0*U_ROUNDOFF*(np.abs(w1x)+np.abs(w1y)+np.abs(w2x)+np.abs(w2y))+SUBNORM_PAD
    m1_sq=w1x*w1x+w1y*w1y;m2_sq=w2x*w2x+w2y*w2y;u1=(m1_sq>=m2_sq)&(m1_sq>0.0);u2=(~u1)&(m2_sq>0.0)
    wx=np.where(u1,w1x,np.where(u2,w2x,one_p_kc));wy=np.where(u1,w1y,np.where(u2,w2y,kc0))
    inv_m=1.0/np.sqrt(wx*wx+wy*wy);mq1=wx*inv_m;mq2=wy*inv_m;so_lo=(mq1*mq1+mq2*mq2)*DOWN_MUL
    if np.any(~np.isfinite(so_lo))or np.any(so_lo<=0.5):undec.append((cur_idx,max_sk,max_sp));break
    mq_l1=np.abs(mq1)+np.abs(mq2)
    r1=((np.abs(mq1*w1x+mq2*w1y)+np.abs(mq1*w2x+mq2*w2y)+np.abs(mq1+mq2)*q_p+np.abs(mq1)*q_t+mq_l1*(dt_o_err+dot_o_err))/so_lo)*UP_MUL+SUBNORM_PAD
    r2=((np.abs(-mq2*w1x+mq1*w1y)+np.abs(-mq2*w2x+mq1*w2y)+np.abs(-mq2+mq1)*q_p+np.abs(mq2)*q_t+mq_l1*(dt_o_err+dot_o_err))/so_lo)*UP_MUL+SUBNORM_PAD
    q1,q2=mq1,mq2;p0,p1,p2,p3,p4,p5=p0_n,p1_n,p2_n,p3_n,p4_n,p5_n;t0,t1,t2,t3,t4,t5=t0_n,t1_n,t2_n,t3_n,t4_n,t5_n
    max_sk=np.maximum(max_sk,np.abs(t1)+np.abs(t3)+0.5*np.abs(t4));max_sp=np.maximum(max_sp,np.abs(t2)+np.abs(t5)+0.5*np.abs(t4))
   else:
    undec.append((cur_idx,max_sk,max_sp))
   if undec:
    rem=np.concatenate([x[0]for x in undec]);sk=np.concatenate([x[1]for x in undec]);sp=np.concatenate([x[2]for x in undec])
    rkl,rkh,rpl,rph=kl[rem],kh[rem],pl[rem],ph[rem]
    split_k=np.where((sk==0.0)&(sp==0.0),(rkh-rkl)>=(rph-rpl),sk>=sp)
    if np.any(split_k):
     km=0.5*(rkl[split_k]+rkh[split_k])
     if np.any((km<=rkl[split_k])|(km>=rkh[split_k])):raise RuntimeError("K underflow")
     next_kl.extend([rkl[split_k],km]);next_kh.extend([km,rkh[split_k]]);next_pl.extend([rpl[split_k],rpl[split_k]]);next_ph.extend([rph[split_k],rph[split_k]])
    if np.any(~split_k):
     pm=0.5*(rpl[~split_k]+rph[~split_k])
     if np.any((pm<=rpl[~split_k])|(pm>=rph[~split_k])):raise RuntimeError("p underflow")
     next_kl.extend([rkl[~split_k],rkl[~split_k]]);next_kh.extend([rkh[~split_k],rkh[~split_k]]);next_pl.extend([rpl[~split_k],pm]);next_ph.extend([pm,rph[~split_k]])
  if next_kl:
   cur_kl=np.concatenate(next_kl);cur_kh=np.concatenate(next_kh);cur_pl=np.concatenate(next_pl);cur_ph=np.concatenate(next_ph);depth+=1
  else:
   break
 print(f"Stage-2 {label}: boxes={total_boxes}, max_d={depth}, max_k={max_k_used}, time={time.time()-t_start:.2f}s",file=sys.stderr,flush=True)
 return total_boxes
def s_split_val(a):
 c=SPLIT*a
 ah=c-(c-a)
 return ah,a-ah
def s_two_sum(a,b):
 s=a+b
 v=s-a
 return s,(a-(s-v))+(b-v)
def s_two_prod_ps(a,ah,al,b,bh,bl):
 p=a*b
 return p,((ah*bh-p)+ah*bl+al*bh)+al*bl
def s_dd_add(ah,al,bh,bl):
 sh,sl=s_two_sum(ah,bh)
 return s_two_sum(sh,sl+(al+bl))
def s_dd_sub(ah,al,bh,bl):
 sh,sl=s_two_sum(ah,-bh)
 return s_two_sum(sh,sl+(al-bl))
def s_dd_mul_ps(a,ah,al,a_lo,b,bh,bl,b_lo):
 p,pe=s_two_prod_ps(a,ah,al,b,bh,bl)
 return s_two_sum(p,pe+(a*b_lo+a_lo*b))
def trig_center_dd_scalar(th,tl):

 idx=round(th*INV_H)
 if idx<0 or idx>32768:
  raise RuntimeError("trig_center_dd index out of certified range.")
 ah=AH_LIST[idx];al=AL_LIST[idx]
 sah=sin_hi_list[idx];sal=sin_lo_list[idx]
 cah=cos_hi_list[idx];cal=cos_lo_list[idx]
 sah_h=sin_hh_list[idx];sah_l=sin_hl_list[idx]
 cah_h=cos_hh_list[idx];cah_l=cos_hl_list[idx]
 rh,rl=s_dd_sub(th,tl,ah,al)
 if abs(rh)>0.00012 or abs(rl)>1e-19:
  raise RuntimeError("trig_center_dd reduced angle out of certified range.")
 rh_h,rh_l=s_split_val(rh)
 r2h,r2l=s_two_prod_ps(rh,rh_h,rh_l,rh,rh_h,rh_l)
 r2l=r2l+2.0*rh*rl
 sr_h=rh
 sr_l=rl+rh*r2h*(-INV6_FL+r2h*INV120_FL)
 omc_h=0.5*r2h
 omc_l=0.5*r2l+r2h*r2h*(-INV24_FL+r2h*(1.0/720.0))
 omc_hh,omc_hl=s_split_val(omc_h)
 t1h,t1l=s_two_prod_ps(cah,cah_h,cah_l,sr_h,rh_h,rh_l)
 t1l=t1l+cah*sr_l+cal*sr_h
 t2h,t2l=s_two_prod_ps(sah,sah_h,sah_l,omc_h,omc_hh,omc_hl)
 t2l=t2l+sah*omc_l+sal*omc_h
 ds_h,ds_l=s_dd_sub(t1h,t1l,t2h,t2l)
 sh,sl=s_dd_add(sah,sal,ds_h,ds_l)
 t3h,t3l=s_two_prod_ps(sah,sah_h,sah_l,sr_h,rh_h,rh_l)
 t3l=t3l+sah*sr_l+sal*sr_h
 t4h,t4l=s_two_prod_ps(cah,cah_h,cah_l,omc_h,omc_hh,omc_hl)
 t4l=t4l+cah*omc_l+cal*omc_h
 dc_h,dc_l=s_dd_add(t3h,t3l,t4h,t4l)
 ch,cl=s_dd_sub(cah,cal,dc_h,dc_l)
 return sh,sl,ch,cl
def pf2_tm5_scalar_init(kl,kh,pl,ph,k_ref,c0_h):
 U=U_ROUNDOFF;UP=UP_MUL;SUB=SUBNORM_PAD
 skh,skl=s_two_sum(kl,kh)
 k0h=0.5*skh;k0l=0.5*skl
 d1h,d1l=s_dd_sub(kh,0.0,k0h,k0l)
 d2h,d2l=s_dd_sub(k0h,k0l,kl,0.0)
 dk=math.nextafter(max(abs(d1h)+abs(d1l),abs(d2h)+abs(d2l))*UP,math.inf)
 sph,spl=s_two_sum(pl,ph)
 pt0h=0.5*sph;pt0l=0.5*spl
 dp1h,dp1l=s_dd_sub(ph,0.0,pt0h,pt0l)
 dp2h,dp2l=s_dd_sub(pt0h,pt0l,pl,0.0)
 dpt=math.nextafter(max(abs(dp1h)+abs(dp1l),abs(dp2h)+abs(dp2l))*UP,math.inf)
 k0_hh,k0_hl=s_split_val(k0h)
 c0_hh_s,c0_hl_s=s_split_val(c0_h)
 dkr_h,dkr_l=s_dd_sub(k0h,k0l,k_ref,0.0)
 dkr_hh,dkr_hl=s_split_val(dkr_h)
 sh_h,sh_l=s_dd_mul_ps(c0_h,c0_hh_s,c0_hl_s,0.0,dkr_h,dkr_hh,dkr_hl,dkr_l)
 p0h,p0l=s_dd_add(pt0h,pt0l,sh_h,sh_l)
 p_hi=[0.0]*20
 p_hi[0]=c0_h*dk;p_hi[1]=dpt
 t0h=PI_HI;t0l=PI_LO
 t_hi=[0.0]*20
 q1=1.0;q2=0.0
 osx=[0.0]*5;osy=[0.0]*5
 r1=2.0**-100
 r2=(2.0*U*abs(c0_h)*dk+1e-29)*UP+SUB
 vt0h=1.0;vt0l=0.0;vt_hi=[0.0]*14
 vp0h=0.5*k0h;vp0l=0.5*k0l;vp_hi=[0.0]*14;vp_hi[0]=0.5*dk
 vq1=1.0;vq2=0.0
 vsx=[0.0]*5;vsy=[0.0]*5
 vr1=1e-29;vr2=1e-29
 max_sk=0.0;max_sp=0.0
 return(k0h,k0l,k0_hh,k0_hl,dk,p0h,p0l,t0h,t0l,p_hi,t_hi,q1,q2,osx,osy,r1,r2,vt0h,vt0l,vp0h,vp0l,vt_hi,vp_hi,vq1,vq2,vsx,vsy,vr1,vr2,max_sk,max_sp,)
def pf2_tm5_scalar_run(state,start_step,max_iter):

 U=U_ROUNDOFF;UP=UP_MUL;DN=DOWN_MUL;SUB=SUBNORM_PAD
 (k0h,k0l,k0_hh,k0_hl,dk,p0h,p0l,t0h,t0l,p_hi,t_hi,q1,q2,osx,osy,r1,r2,vt0h,vt0l,vp0h,vp0l,vt_hi,vp_hi,vq1,vq2,vsx,vsy,vr1,vr2,max_sk,max_sp)=state
 sqrt=math.sqrt
 isfinite=math.isfinite
 nextafter=math.nextafter
 TPI_HI_L=TPI_HI
 TPI_LO_L=TPI_LO
 TPI_2=2.0*TPI_HI
 TPI_HH_L=TPI_HH;TPI_HL_L=TPI_HL
 TPI_LH_L=TPI_LH;TPI_LL_L=TPI_LL
 for step in range(start_step,max_iter):
  s0h,s0l,c0h,c0l=trig_center_dd_scalar(t0h,t0l)
  s0=s0h;c0_t=c0h
  os_x_all=(abs(osx[0])+abs(osx[1])+abs(osx[2])+abs(osx[3])+abs(osx[4]))
  tr=((abs(q1)+os_x_all)*r1+abs(q2)*r2)*UP+SUB
  at=[abs(v)for v in t_hi]
  d1=(at[0]+at[1])*UP
  d2=(at[2]+at[3]+at[4])*UP
  d3=(at[5]+at[6]+at[7]+at[8])*UP
  d4=(at[9]+at[10]+at[11]+at[12]+at[13])*UP
  d5=(at[14]+at[15]+at[16]+at[17]+at[18]+at[19])*UP
  d_poly=(d1+d2+d3+d4+d5)*UP+SUB
  rad_t=(d_poly+tr)*UP+SUB
  c2_2=d1*d1;c2_3=2.0*d1*d2
  c2_4=2.0*d1*d3+d2*d2;c2_5=2.0*(d1*d4+d2*d3)
  ov2=(2.0*d1*d5+2.0*d2*(d4+d5)+d3*(d3+2.0*(d4+d5))+(d4+d5)*(d4+d5))*UP+SUB
  c3_3=c2_2*d1;c3_4=c2_2*d2+c2_3*d1
  c3_5=c2_2*d3+c2_3*d2+c2_4*d1
  ov3=(c2_2*(d4+d5)+c2_3*(d3+d4+d5)+c2_4*(d2+d3+d4+d5)+c2_5*d_poly+ov2*d_poly)*UP+SUB
  c4_4=c3_3*d1;c4_5=c3_3*d2+c3_4*d1
  ov4=(c3_3*(d3+d4+d5)+c3_4*(d2+d3+d4+d5)+c3_5*d_poly+ov3*d_poly)*UP+SUB
  ov5=(c4_4*(d2+d3+d4+d5)+c4_5*d_poly+ov4*d_poly)*UP+SUB
  dp2=d_poly*d_poly;dp3=dp2*d_poly
  rem_trig_p=(TRIG_DD_ERR*(1.0+d_poly+0.5*dp2+INV6_UP*dp3+INV24_UP*dp2*dp2+INV120_UP*dp3*dp2)+INV720_UP*dp3*dp3)*UP+SUB
  t1=t_hi[0];t2=t_hi[1];t3=t_hi[2];t4=t_hi[3];t5=t_hi[4]
  t1t1=t1*t1;t1t2=t1*t2;t2t2=t2*t2
  q=[0.0]*18
  q[0]=t1t1;q[1]=2.0*t1t2;q[2]=t2t2
  two_t1=2.0*t1;two_t2=2.0*t2
  for i in range(3):
   q[3+i]=two_t1*t_hi[2+i]
  q[6]=0.0
  for i in range(3):
   q[4+i]+=two_t2*t_hi[2+i]
  for i in range(4):
   q[7+i]=two_t1*t_hi[5+i]
  q[11]=0.0
  for i in range(4):
   q[8+i]+=two_t2*t_hi[5+i]
  p2sq0=t3*t3;p2sq1=2.0*t3*t4;p2sq2=2.0*t3*t5+t4*t4
  p2sq3=2.0*t4*t5;p2sq4=t5*t5
  q[7]+=p2sq0;q[8]+=p2sq1;q[9]+=p2sq2;q[10]+=p2sq3;q[11]+=p2sq4
  for i in range(5):
   q[12+i]=two_t1*t_hi[9+i]
  q[17]=0.0
  for i in range(5):
   q[13+i]+=two_t2*t_hi[9+i]
  two_t3=2.0*t3;two_t4=2.0*t4;two_t5=2.0*t5
  for i in range(4):
   q[12+i]+=two_t3*t_hi[5+i]
  for i in range(4):
   q[13+i]+=two_t4*t_hi[5+i]
  for i in range(4):
   q[14+i]+=two_t5*t_hi[5+i]
  c=[0.0]*15
  c[0]=t1t1*t1;c[1]=3.0*t1t1*t2;c[2]=3.0*t1*t2t2;c[3]=t2t2*t2
  three_q0=3.0*q[0];three_q1=3.0*q[1];three_q2=3.0*q[2]
  for i in range(3):
   c[4+i]=three_q0*t_hi[2+i]
  c[7]=0.0;c[8]=0.0
  for i in range(3):
   c[5+i]+=three_q1*t_hi[2+i]
  for i in range(3):
   c[6+i]+=three_q2*t_hi[2+i]
  for i in range(4):
   c[9+i]=three_q0*t_hi[5+i]
  c[13]=0.0;c[14]=0.0
  for i in range(4):
   c[10+i]+=three_q1*t_hi[5+i]
  for i in range(4):
   c[11+i]+=three_q2*t_hi[5+i]
  t1_3=3.0*t1;t2_3=3.0*t2
  c[9]+=t1_3*p2sq0
  c[10]+=t1_3*p2sq1+t2_3*p2sq0
  c[11]+=t1_3*p2sq2+t2_3*p2sq1
  c[12]+=t1_3*p2sq3+t2_3*p2sq2
  c[13]+=t1_3*p2sq4+t2_3*p2sq3
  c[14]+=t2_3*p2sq4
  f=[0.0]*11
  f[0]=t1t1*t1t1;f[1]=4.0*t1t1*t1t2;f[2]=6.0*t1t1*t2t2
  f[3]=4.0*t1t2*t2t2;f[4]=t2t2*t2t2
  four_c0=4.0*c[0];four_c1=4.0*c[1];four_c2=4.0*c[2];four_c3=4.0*c[3]
  for i in range(3):
   f[5+i]=four_c0*t_hi[2+i]
  f[8]=0.0;f[9]=0.0;f[10]=0.0
  for i in range(3):
   f[6+i]+=four_c1*t_hi[2+i]
  for i in range(3):
   f[7+i]+=four_c2*t_hi[2+i]
  for i in range(3):
   f[8+i]+=four_c3*t_hi[2+i]
  g=[0.0]*6
  g[0]=f[0]*t1;g[1]=5.0*c[0]*t1*t2;g[2]=10.0*t1t1*t1*t2t2
  g[3]=10.0*t1t1*t2*t2t2;g[4]=5.0*t1*t2t2*t2t2;g[5]=f[4]*t2
  s0_hh,s0_hl=s_split_val(s0h)
  c0_hh,c0_hl=s_split_val(c0h)
  ct_hi=[(-s0)*t_hi[i]for i in range(14)]
  h0=0.5*c0_t;h1=INV6_FL*s0;h2=INV24_FL*c0_t
  for i in range(12):
   ct_hi[2+i]-=h0*q[i]
  for i in range(9):
   ct_hi[5+i]+=h1*c[i]
  for i in range(5):
   ct_hi[9+i]+=h2*f[i]
  abs_s0=abs(s0);abs_c0=abs(c0_t)
  sin_xi_bnd=min(1.0,abs_s0+rad_t+TRIG_DD_ERR)
  cos_d5=(abs_s0*d5+0.5*abs_c0*(c2_5+ov2)+INV6_UP*abs_s0*(c3_5+ov3)+INV24_UP*abs_c0*(c4_5+ov4)+INV120_UP*abs_s0*(c4_4*d1+ov5))
  poly_hi_s=(d2+d3+d4+d5+c2_2+c2_3+c2_4+c2_5+c3_3+c3_4+c3_5+c4_4+c4_5+c4_4*d1)
  poly_d=d1+poly_hi_s
  cos_poly_err=(cos_d5+rem_trig_p+96.0*U*poly_d+1e-29)*UP+SUB
  cos_rem=(sin_xi_bnd*tr+cos_poly_err)*UP+SUB
  kc0h,kc0l=s_dd_mul_ps(k0h,k0_hh,k0_hl,k0l,c0h,c0_hh,c0_hl,c0l)
  kc0=kc0h
  kc_hi=[k0h*ct_hi[i]for i in range(14)]
  kc_hi[0]+=dk*c0_t
  for i in range(2):
   kc_hi[2+i]+=dk*ct_hi[i]
  for i in range(3):
   kc_hi[5+i]+=dk*ct_hi[2+i]
  for i in range(4):
   kc_hi[9+i]+=dk*ct_hi[5+i]
  kc_ho=dk*(abs(ct_hi[9])+abs(ct_hi[10])+abs(ct_hi[11])+abs(ct_hi[12])+abs(ct_hi[13]))
  kc_fl=96.0*U*((k0h+dk)*poly_d+dk)+1e-29
  kc_rem=(kc_ho+(k0h+dk)*cos_rem+kc_fl)*UP+SUB
  ak=[abs(v)for v in kc_hi]
  kc1s=ak[0]+ak[1];kc2s=ak[2]+ak[3]+ak[4]
  kc3s=ak[5]+ak[6]+ak[7]+ak[8]
  kc4s=ak[9]+ak[10]+ak[11]+ak[12]+ak[13]
  dc_rem_o=(abs(kc0l)+kc3s+kc4s+kc_ho+(k0h+dk)*cos_poly_err+kc_fl)*UP+SUB
  dc_rem_v=(dc_rem_o+(k0h+dk)*sin_xi_bnd*tr)*UP+SUB
  kc0_hh,kc0_hl=s_split_val(kc0h);vt0_hh,vt0_hl=s_split_val(vt0h)
  pr0h,pr0l=s_dd_mul_ps(kc0h,kc0_hh,kc0_hl,kc0l,vt0h,vt0_hh,vt0_hl,vt0l)
  vt0=vt0h
  pr_hi=[kc0*vt_hi[i]+kc_hi[i]*vt0 for i in range(14)]
  for i in range(2):
   pr_hi[2+i]+=kc_hi[0]*vt_hi[i]
  for i in range(2):
   pr_hi[3+i]+=kc_hi[1]*vt_hi[i]
  for i in range(3):
   pr_hi[5+i]+=kc_hi[0]*vt_hi[2+i]
  for i in range(3):
   pr_hi[6+i]+=kc_hi[1]*vt_hi[2+i]
  for i in range(3):
   pr_hi[5+i]+=vt_hi[0]*kc_hi[2+i]
  for i in range(3):
   pr_hi[6+i]+=vt_hi[1]*kc_hi[2+i]
  for i in range(4):
   pr_hi[9+i]+=kc_hi[0]*vt_hi[5+i]
  for i in range(4):
   pr_hi[10+i]+=kc_hi[1]*vt_hi[5+i]
  for i in range(4):
   pr_hi[9+i]+=vt_hi[0]*kc_hi[5+i]
  for i in range(4):
   pr_hi[10+i]+=vt_hi[1]*kc_hi[5+i]
  for i in range(3):
   pr_hi[9+i]+=kc_hi[2]*vt_hi[2+i]
  for i in range(3):
   pr_hi[10+i]+=kc_hi[3]*vt_hi[2+i]
  for i in range(3):
   pr_hi[11+i]+=kc_hi[4]*vt_hi[2+i]
  avt=[abs(v)for v in vt_hi]
  vt1s=avt[0]+avt[1];vt2s=avt[2]+avt[3]+avt[4]
  vt3s=avt[5]+avt[6]+avt[7]+avt[8]
  vt4s=avt[9]+avt[10]+avt[11]+avt[12]+avt[13]
  prod_ho=(kc1s*vt4s+kc2s*(vt3s+vt4s)+kc3s*(vt2s+vt3s+vt4s)+kc4s*(vt1s+vt2s+vt3s+vt4s))*UP
  vt_poly_s=vt1s+vt2s+vt3s+vt4s
  kc_poly_s=kc1s+kc2s+kc3s+kc4s
  vt_tot=(abs(vt0h)+abs(vt0l)+vt_poly_s)*UP+SUB
  vp_poly_s=0.0
  for v in vp_hi:
   vp_poly_s+=abs(v)
  vp0h_n,vp0l_n=s_dd_add(vp0h,vp0l,pr0h,pr0l)
  vp_hi_n=[vp_hi[i]+pr_hi[i]for i in range(14)]
  vt0h_n,vt0l_n=s_dd_add(vt0h,vt0l,vp0h_n,vp0l_n)
  vt_hi_n=[vt_hi[i]+vp_hi_n[i]for i in range(14)]
  vpn_poly_s=0.0
  for v in vp_hi_n:
   vpn_poly_s+=abs(v)
  vp_fl=(96.0*U*(vp_poly_s+abs(kc0)*vt_poly_s+kc_poly_s*vt_tot)+1e-29*(abs(vp0h)+abs(vt0h)+1.0))
  vt_fl=(32.0*U*(vt_poly_s+vpn_poly_s)+1e-29*(abs(vt0h)+abs(vp0h_n)+1.0))
  abs_vsx=[abs(v)for v in vsx]
  vs1_x=abs_vsx[0]+abs_vsx[1]
  vs2_x=abs_vsx[2]+abs_vsx[3]+abs_vsx[4]
  vs_x_all=vs1_x+vs2_x
  v_quad_err=(((kc1s*vs2_x+kc2s*vs_x_all)+dc_rem_v*(abs(vq1)+vs_x_all))*vr1+(kc1s+kc2s+dc_rem_v)*abs(vq2)*vr2)*UP+SUB
  q_vp=(prod_ho+kc_rem*vt_tot+v_quad_err+vp_fl)*UP+SUB
  q_vt=vt_fl*UP+SUB
  one_p_kc=1.0+kc0
  w0x=one_p_kc*vq1+vq2;w0y=kc0*vq1+vq2
  wsx=[one_p_kc*vsx[i]+vsy[i]for i in range(5)]
  wsy=[kc0*vsx[i]+vsy[i]for i in range(5)]
  wsx[0]+=kc_hi[0]*vq1;wsy[0]+=kc_hi[0]*vq1
  wsx[1]+=kc_hi[1]*vq1;wsy[1]+=kc_hi[1]*vq1
  dk_v0=kc_hi[0]*vsx[0]+kc_hi[2]*vq1
  dk_v1=kc_hi[0]*vsx[1]+kc_hi[1]*vsx[0]+kc_hi[3]*vq1
  dk_v2=kc_hi[1]*vsx[1]+kc_hi[4]*vq1
  wsx[2]+=dk_v0;wsy[2]+=dk_v0
  wsx[3]+=dk_v1;wsy[3]+=dk_v1
  wsx[4]+=dk_v2;wsy[4]+=dk_v2
  u2x=(-one_p_kc*vq2+vq1)*vr2
  u2y=(-kc0*vq2+vq1)*vr2
  L_v=sqrt(w0x*w0x+w0y*w0y)
  inv_Lv=(1.0/L_v)if L_v>0.0 else 0.0
  nq1=w0x*inv_Lv;nq2=w0y*inv_Lv
  nvsx=[wsx[i]*inv_Lv for i in range(5)]
  nvsy=[wsy[i]*inv_Lv for i in range(5)]
  sv_lo=(nq1*nq1+nq2*nq2)*DN
  vs_l1=(abs(vsx[0])+abs(vsx[1])+abs(vsx[2])+abs(vsx[3])+abs(vsx[4])+abs(vsy[0])+abs(vsy[1])+abs(vsy[2])+abs(vsy[3])+abs(vsy[4]))
  f_v_err=(48.0*U*((abs(one_p_kc)+1.0)*(1.0+vs_l1)+(kc1s+kc2s)*(1.0+vs_x_all))*vr1+24.0*U*(abs(one_p_kc)+1.0)*vr2+SUB)*UP
  nq_l1=abs(nq1)+abs(nq2)
  s_dot_v=(4.0*U*nq_l1*(abs(nvsx[0])+abs(nvsx[1])+abs(nvsx[2])+abs(nvsx[3])+abs(nvsx[4])+abs(nvsy[0])+abs(nvsy[1])+abs(nvsy[2])+abs(nvsy[3])+abs(nvsy[4]))+SUB)
  sig1_v=(abs(nq1*nvsx[0]+nq2*nvsy[0])+abs(nq1*nvsx[1]+nq2*nvsy[1])+abs(nq1*nvsx[2]+nq2*nvsy[2])+abs(nq1*nvsx[3]+nq2*nvsy[3])+abs(nq1*nvsx[4]+nq2*nvsy[4])+s_dot_v)*UP+SUB
  sig2_v=(abs(-nq2*nvsx[0]+nq1*nvsy[0])+abs(-nq2*nvsx[1]+nq1*nvsy[1])+abs(-nq2*nvsx[2]+nq1*nvsy[2])+abs(-nq2*nvsx[3]+nq1*nvsy[3])+abs(-nq2*nvsx[4]+nq1*nvsy[4])+s_dot_v)*UP+SUB
  denom_v=(sv_lo-sig1_v)*DN
  u2_dot_v=4.0*U*nq_l1*(abs(u2x)+abs(u2y))+SUB
  safe_dv=denom_v if denom_v>0.5 else 1.0
  safe_sv=sv_lo if sv_lo>0.5 else 1.0
  d_par_v=(abs(nq1*u2x+nq2*u2y)+abs(nq1+nq2)*q_vp+abs(nq1)*q_vt+nq_l1*f_v_err+u2_dot_v)*UP+SUB
  d_prp_v=(abs(-nq2*u2x+nq1*u2y)+abs(-nq2+nq1)*q_vp+abs(nq2)*q_vt+nq_l1*f_v_err+u2_dot_v)*UP+SUB
  alpha_v=(d_par_v/safe_dv)*UP+SUB
  vr1=(L_v*vr1+alpha_v)*UP+SUB
  vr2=((d_prp_v+alpha_v*sig2_v)/safe_sv)*UP+SUB
  vq1,vq2,vsx,vsy=nq1,nq2,nvsx,nvsy
  vt0h,vt0l,vt_hi=vt0h_n,vt0l_n,vt_hi_n
  vp0h,vp0l,vp_hi=vp0h_n,vp0l_n,vp_hi_n
  vtr_n=((abs(vq1)+abs(vsx[0])+abs(vsx[1])+abs(vsx[2])+abs(vsx[3])+abs(vsx[4]))*vr1+abs(vq2)*vr2)*UP+SUB
  rad_vt_n=(abs(vt0l)+abs(vt_hi[0])+abs(vt_hi[1])+abs(vt_hi[2])+abs(vt_hi[3])+abs(vt_hi[4])+abs(vt_hi[5])+abs(vt_hi[6])+abs(vt_hi[7])+abs(vt_hi[8])+abs(vt_hi[9])+abs(vt_hi[10])+abs(vt_hi[11])+abs(vt_hi[12])+abs(vt_hi[13])+vtr_n)*UP+SUB
  vt_hi_bnd=nextafter(vt0h+rad_vt_n,math.inf)
  bad_v=((not isfinite(vt_hi_bnd))or(not isfinite(denom_v))or(not isfinite(sv_lo))or(denom_v<=0.5)or(sv_lo<=0.5)or(not isfinite(L_v))or(L_v<=0.0))
  killed=(not bad_v)and(vt_hi_bnd<=0.0)
  indet=(not killed)and(bad_v or(rad_t>0.05)or(vtr_n>1e4))
  if killed:
   return("killed",step+1,0.0,0.0)
  if indet:
   return("indet",step,max_sk,max_sp)
  if max(abs(vt0h),abs(vp0h))>1e6:
   inv_s=2.0**-20
   vt0h*=inv_s;vt0l*=inv_s;vp0h*=inv_s;vp0l*=inv_s
   vt_hi=[v*inv_s for v in vt_hi]
   vp_hi=[v*inv_s for v in vp_hi]
   vr1*=inv_s;vr2*=inv_s
  st_hi=[c0_t*t_hi[i]for i in range(20)]
  h0s=0.5*s0;h1c=INV6_FL*c0_t;h2s=INV24_FL*s0;h3c=INV120_FL*c0_t
  for i in range(18):
   st_hi[2+i]-=h0s*q[i]
  for i in range(15):
   st_hi[5+i]-=h1c*c[i]
  for i in range(11):
   st_hi[9+i]+=h2s*f[i]
  for i in range(6):
   st_hi[14+i]+=h3c*g[i]
  sin_rem_poly=(0.5*abs_s0*ov2+INV6_UP*abs_c0*ov3+INV24_UP*abs_s0*ov4+INV120_UP*abs_c0*ov5+rem_trig_p+0.5*tr*tr+4.0*U*d1+96.0*U*poly_hi_s+1e-29)*UP+SUB
  ks0h,ks0l=s_dd_mul_ps(k0h,k0_hh,k0_hl,k0l,s0h,s0_hh,s0_hl,s0l)
  ks_hi=[k0h*st_hi[i]for i in range(20)]
  ks_hi[0]+=dk*s0
  for i in range(2):
   ks_hi[2+i]+=dk*st_hi[i]
  for i in range(3):
   ks_hi[5+i]+=dk*st_hi[2+i]
  for i in range(4):
   ks_hi[9+i]+=dk*st_hi[5+i]
  for i in range(5):
   ks_hi[14+i]+=dk*st_hi[9+i]
  ks_ho=dk*(abs(st_hi[14])+abs(st_hi[15])+abs(st_hi[16])+abs(st_hi[17])+abs(st_hi[18])+abs(st_hi[19]))
  p1_s=abs(p_hi[0])+abs(p_hi[1])
  p_hi_s=0.0
  for i in range(2,20):
   p_hi_s+=abs(p_hi[i])
  t_hi_s=0.0
  for i in range(2,20):
   t_hi_s+=abs(t_hi[i])
  p0h_n,p0l_n=s_dd_add(p0h,p0l,ks0h,ks0l)
  p_hi_n=[p_hi[i]+ks_hi[i]for i in range(20)]
  t0_raw_h,t0_raw_l=s_dd_add(t0h,t0l,p0h_n,p0l_n)
  t_hi_n=[t_hi[i]+p_hi_n[i]for i in range(20)]
  if 0.0<=t0_raw_h<TPI_2:
   if t0_raw_h>=TPI_HI_L:
    t0h_n,t0l_n=s_dd_sub(t0_raw_h,t0_raw_l,TPI_HI_L,TPI_LO_L)
   else:
    t0h_n,t0l_n=t0_raw_h,t0_raw_l
   qw_abs=1.0
  else:
   q_wrap=float(math.floor(t0_raw_h/TPI_HI_L))
   qw_h,qw_l=s_split_val(q_wrap)
   wh1,wl1=s_two_prod_ps(q_wrap,qw_h,qw_l,TPI_HI_L,TPI_HH_L,TPI_HL_L)
   wh2,wl2=s_two_prod_ps(q_wrap,qw_h,qw_l,TPI_LO_L,TPI_LH_L,TPI_LL_L)
   sub_h,sub_l=s_dd_add(wh1,wl1,wh2,wl2)
   t0h_n,t0l_n=s_dd_sub(t0_raw_h,t0_raw_l,sub_h,sub_l)
   qw_abs=abs(q_wrap)
  if t0h_n<0.0:
   t0h_n,t0l_n=s_dd_add(t0h_n,t0l_n,TPI_HI_L,TPI_LO_L)
  if t0h_n>TPI_HI_L:
   t0h_n,t0l_n=s_dd_sub(t0h_n,t0l_n,TPI_HI_L,TPI_LO_L)
  pn1_s=abs(p_hi_n[0])+abs(p_hi_n[1])
  pn_hi_s=0.0
  for i in range(2,20):
   pn_hi_s+=abs(p_hi_n[i])
  p_fl=(8.0*U*(p1_s+(k0h+dk)*d1+dk)+96.0*U*(p_hi_s+(k0h+dk)*poly_hi_s)+1e-29)
  t_fl=(4.0*U*(d1+pn1_s)+32.0*U*(t_hi_s+pn_hi_s)+(qw_abs+2.0)*1e-29)
  os1_x=abs(osx[0])+abs(osx[1])
  os2_x=abs(osx[2])+abs(osx[3])+abs(osx[4])
  os_x_tot=os1_x+os2_x
  o_quad_err=(((kc1s*os2_x+kc2s*os_x_tot)+dc_rem_o*(abs(q1)+os_x_tot))*r1+(kc1s+kc2s+dc_rem_o)*abs(q2)*r2)*UP+SUB
  q_p=(ks_ho+(k0h+dk)*sin_rem_poly+o_quad_err+p_fl)*UP+SUB
  q_t=t_fl*UP+SUB
  ow0x=one_p_kc*q1+q2;ow0y=kc0*q1+q2
  owsx=[one_p_kc*osx[i]+osy[i]for i in range(5)]
  owsy=[kc0*osx[i]+osy[i]for i in range(5)]
  owsx[0]+=kc_hi[0]*q1;owsy[0]+=kc_hi[0]*q1
  owsx[1]+=kc_hi[1]*q1;owsy[1]+=kc_hi[1]*q1
  dk_o0=kc_hi[0]*osx[0]+kc_hi[2]*q1
  dk_o1=kc_hi[0]*osx[1]+kc_hi[1]*osx[0]+kc_hi[3]*q1
  dk_o2=kc_hi[1]*osx[1]+kc_hi[4]*q1
  owsx[2]+=dk_o0;owsy[2]+=dk_o0
  owsx[3]+=dk_o1;owsy[3]+=dk_o1
  owsx[4]+=dk_o2;owsy[4]+=dk_o2
  ou2x=(-one_p_kc*q2+q1)*r2
  ou2y=(-kc0*q2+q1)*r2
  L_o=sqrt(ow0x*ow0x+ow0y*ow0y)
  inv_Lo=(1.0/L_o)if L_o>0.0 else 0.0
  mq1=ow0x*inv_Lo;mq2=ow0y*inv_Lo
  nosx=[owsx[i]*inv_Lo for i in range(5)]
  nosy=[owsy[i]*inv_Lo for i in range(5)]
  so_lo=(mq1*mq1+mq2*mq2)*DN
  os_l1=(abs(osx[0])+abs(osx[1])+abs(osx[2])+abs(osx[3])+abs(osx[4])+abs(osy[0])+abs(osy[1])+abs(osy[2])+abs(osy[3])+abs(osy[4]))
  f_o_err=(48.0*U*((abs(one_p_kc)+1.0)*(1.0+os_l1)+(kc1s+kc2s)*(1.0+os_x_tot))*r1+24.0*U*(abs(one_p_kc)+1.0)*r2+SUB)*UP
  mq_l1=abs(mq1)+abs(mq2)
  s_dot_o=(4.0*U*mq_l1*(abs(nosx[0])+abs(nosx[1])+abs(nosx[2])+abs(nosx[3])+abs(nosx[4])+abs(nosy[0])+abs(nosy[1])+abs(nosy[2])+abs(nosy[3])+abs(nosy[4]))+SUB)
  sig1_o=(abs(mq1*nosx[0]+mq2*nosy[0])+abs(mq1*nosx[1]+mq2*nosy[1])+abs(mq1*nosx[2]+mq2*nosy[2])+abs(mq1*nosx[3]+mq2*nosy[3])+abs(mq1*nosx[4]+mq2*nosy[4])+s_dot_o)*UP+SUB
  sig2_o=(abs(-mq2*nosx[0]+mq1*nosy[0])+abs(-mq2*nosx[1]+mq1*nosy[1])+abs(-mq2*nosx[2]+mq1*nosy[2])+abs(-mq2*nosx[3]+mq1*nosy[3])+abs(-mq2*nosx[4]+mq1*nosy[4])+s_dot_o)*UP+SUB
  denom_o=(so_lo-sig1_o)*DN
  bad_o=((not isfinite(denom_o))or(not isfinite(so_lo))or(denom_o<=0.5)or(so_lo<=0.5)or(not isfinite(L_o))or(L_o<=0.0))
  if bad_o:
   return("indet",step,max_sk,max_sp)
  u2_dot_o=4.0*U*mq_l1*(abs(ou2x)+abs(ou2y))+SUB
  d_par_o=(abs(mq1*ou2x+mq2*ou2y)+abs(mq1+mq2)*q_p+abs(mq1)*q_t+mq_l1*f_o_err+u2_dot_o)*UP+SUB
  d_prp_o=(abs(-mq2*ou2x+mq1*ou2y)+abs(-mq2+mq1)*q_p+abs(mq2)*q_t+mq_l1*f_o_err+u2_dot_o)*UP+SUB
  alpha_o=(d_par_o/denom_o)*UP+SUB
  r1=(L_o*r1+alpha_o)*UP+SUB
  r2=((d_prp_o+alpha_o*sig2_o)/so_lo)*UP+SUB
  q1,q2,osx,osy=mq1,mq2,nosx,nosy
  p0h,p0l,p_hi=p0h_n,p0l_n,p_hi_n
  t0h,t0l,t_hi=t0h_n,t0l_n,t_hi_n
  m_sk=abs(t_hi_n[0])+abs(t_hi_n[2])+abs(t_hi_n[5])+abs(t_hi_n[9])
  if m_sk>max_sk:
   max_sk=m_sk
  m_sp=abs(t_hi_n[1])+abs(t_hi_n[4])+abs(t_hi_n[8])+abs(t_hi_n[13])
  if m_sp>max_sp:
   max_sp=m_sp
 return("indet",max_iter,max_sk,max_sp)
def pf2_tm5_scalar_one(kl,kh,pl,ph,k_ref,c0_h,max_iter):
 state=pf2_tm5_scalar_init(kl,kh,pl,ph,k_ref,c0_h)
 return pf2_tm5_scalar_run(state,0,max_iter)
def certify_dd0_tm5_pf2_mega(kl_in,kh_in,pl_in,ph_in,k_ref,c0=C_SHEAR,max_iter=46000,batch_size=0,scalar_threshold=12,kill_log=None,stats=None,probe_only=False,probe_out=None):

 t_start=time.time()
 c0_h=float(c0)
 U=U_ROUNDOFF;UP=UP_MUL;DN=DOWN_MUL;SUB=SUBNORM_PAD
 tpi_hh,tpi_hl=split_val(TPI_HI)
 tpi_lh,tpi_ll=split_val(TPI_LO)
 prev_err=np.seterr(over="ignore",invalid="ignore")
 try:
  return _certify_dd0_tm5_pf2_loop(kl_in,kh_in,pl_in,ph_in,k_ref,c0_h,max_iter,batch_size,t_start,U,UP,DN,SUB,tpi_hh,tpi_hl,tpi_lh,tpi_ll,scalar_threshold,kill_log,stats,probe_only,probe_out,)
 finally:
  np.seterr(**prev_err)
def _certify_dd0_tm5_pf2_loop(kl_in,kh_in,pl_in,ph_in,k_ref,c0_h,max_iter,batch_size,t_start,U,UP,DN,SUB,tpi_hh,tpi_hl,tpi_lh,tpi_ll,scalar_threshold,kill_log,stats,probe_only=False,probe_out=None,):
 if probe_only:
  n_probe=len(kl_in)
  probe_kill=np.zeros(n_probe,dtype=np.int64)
  probe_undec=[]
  probe_undec_sk=[]
  probe_undec_sp=[]
 cur_kl,cur_kh,cur_pl,cur_ph=kl_in,kh_in,pl_in,ph_in
 total_boxes=0;max_k_used=0;depth=0
 while len(cur_kl)>0:
  n_lvl=len(cur_kl);total_boxes+=n_lvl
  next_kl,next_kh,next_pl,next_ph=[],[],[],[]
  t_lvl=time.time()
  if batch_size is None or batch_size<=0 or batch_size>=n_lvl:
   batches=[(0,n_lvl)]
  else:
   n_batches=max(1,(n_lvl+batch_size-1)//batch_size)
   bs=(n_lvl+n_batches-1)//n_batches
   batches=[(b0,min(b0+bs,n_lvl))for b0 in range(0,n_lvl,bs)]
  for b0,b1 in batches:
   kl=cur_kl[b0:b1];kh=cur_kh[b0:b1]
   pl=cur_pl[b0:b1];ph=cur_ph[b0:b1]
   n=len(kl)
   undec=[]
   if n<=scalar_threshold:
    for i in range(n):
     res=pf2_tm5_scalar_one(float(kl[i]),float(kh[i]),float(pl[i]),float(ph[i]),k_ref,c0_h,max_iter,)
     if res[0]=="killed":
      ks=res[1]
      if probe_only:
       probe_kill[b0+i]=ks
      if kill_log is not None:
       kill_log[i]=ks
      if ks>max_k_used:
       max_k_used=ks
     else:
      undec.append((np.array([i],dtype=np.int64),np.array([res[2]]),np.array([res[3]])))
   else:
    skh,skl=two_sum(kl,kh);k0h,k0l=0.5*skh,0.5*skl
    d1h,d1l=dd_sub(kh,np.zeros(n),k0h,k0l);d2h,d2l=dd_sub(k0h,k0l,kl,np.zeros(n))
    dk=np.nextafter(np.maximum(np.abs(d1h)+np.abs(d1l),np.abs(d2h)+np.abs(d2l))*UP,np.inf)
    sph,spl=two_sum(pl,ph);pt0h,pt0l=0.5*sph,0.5*spl
    dp1h,dp1l=dd_sub(ph,np.zeros(n),pt0h,pt0l);dp2h,dp2l=dd_sub(pt0h,pt0l,pl,np.zeros(n))
    dpt=np.nextafter(np.maximum(np.abs(dp1h)+np.abs(dp1l),np.abs(dp2h)+np.abs(dp2l))*UP,np.inf)
    k0_hh,k0_hl=split_val(k0h)
    c0_arr=np.full(n,c0_h);c0_hh_s,c0_hl_s=split_val(c0_arr)
    dkr_h,dkr_l=dd_sub(k0h,k0l,np.full(n,k_ref),np.zeros(n))
    dkr_hh,dkr_hl=split_val(dkr_h)
    sh_h,sh_l=dd_mul_ps(c0_arr,c0_hh_s,c0_hl_s,np.zeros(n),dkr_h,dkr_hh,dkr_hl,dkr_l)
    p0h,p0l=dd_add(pt0h,pt0l,sh_h,sh_l)
    p_hi=np.zeros((20,n),dtype=np.float64)
    p_hi[0]=c0_h*dk;p_hi[1]=dpt
    t0h=np.full(n,PI_HI);t0l=np.full(n,PI_LO)
    t_hi=np.zeros((20,n),dtype=np.float64)
    q1=np.ones(n);q2=np.zeros(n)
    osx=np.zeros((5,n),dtype=np.float64);osy=np.zeros((5,n),dtype=np.float64)
    r1=np.full(n,2.0**-100)
    r2=(2.0*U*abs(c0_h)*dk+1e-29)*UP+SUB
    vt0h=np.ones(n);vt0l=np.zeros(n);vt_hi=np.zeros((14,n),dtype=np.float64)
    vp0h=0.5*k0h;vp0l=0.5*k0l;vp_hi=np.zeros((14,n),dtype=np.float64);vp_hi[0]=0.5*dk
    vq1=np.ones(n);vq2=np.zeros(n)
    vsx=np.zeros((5,n),dtype=np.float64);vsy=np.zeros((5,n),dtype=np.float64)
    vr1=np.full(n,1e-29);vr2=np.full(n,1e-29)
    max_sk=np.zeros(n);max_sp=np.zeros(n);cur_idx=np.arange(n)
    alive=np.ones(n,dtype=bool);n_dead=0
    q=np.empty((18,n),dtype=np.float64)
    c=np.empty((15,n),dtype=np.float64)
    f=np.empty((11,n),dtype=np.float64)
    g=np.empty((6,n),dtype=np.float64)
    for step in range(max_iter):
     n_alive=int(np.count_nonzero(alive))
     if n_alive==0:
      break
     if n_alive<=scalar_threshold:
      positions=np.flatnonzero(alive)
      for pos in positions.tolist():
       orig=int(cur_idx[pos])
       state=(float(k0h[pos]),float(k0l[pos]),float(k0_hh[pos]),float(k0_hl[pos]),float(dk[pos]),float(p0h[pos]),float(p0l[pos]),float(t0h[pos]),float(t0l[pos]),p_hi[:,pos].tolist(),t_hi[:,pos].tolist(),float(q1[pos]),float(q2[pos]),osx[:,pos].tolist(),osy[:,pos].tolist(),float(r1[pos]),float(r2[pos]),float(vt0h[pos]),float(vt0l[pos]),float(vp0h[pos]),float(vp0l[pos]),vt_hi[:,pos].tolist(),vp_hi[:,pos].tolist(),float(vq1[pos]),float(vq2[pos]),vsx[:,pos].tolist(),vsy[:,pos].tolist(),float(vr1[pos]),float(vr2[pos]),float(max_sk[pos]),float(max_sp[pos]),)
       res=pf2_tm5_scalar_run(state,step,max_iter)
       if res[0]=="killed":
        ks=res[1]
        if probe_only:
         probe_kill[b0+int(orig)]=ks
        if kill_log is not None:
         kill_log[orig]=ks
        if ks>max_k_used:
         max_k_used=ks
       else:
        undec.append((np.array([orig],dtype=np.int64),np.array([res[2]]),np.array([res[3]])))
      break
     m=len(cur_idx)
     s0h,s0l,c0h,c0l=trig_center_dd(t0h,t0l)
     s0=s0h;c0_t=c0h
     os_x_all=np.abs(osx).sum(axis=0)
     tr=((np.abs(q1)+os_x_all)*r1+np.abs(q2)*r2)*UP+SUB
     abs_t=np.abs(t_hi)
     d1=abs_t[0:2].sum(axis=0)*UP
     d2=abs_t[2:5].sum(axis=0)*UP
     d3=abs_t[5:9].sum(axis=0)*UP
     d4=abs_t[9:14].sum(axis=0)*UP
     d5=abs_t[14:20].sum(axis=0)*UP
     d_poly=(d1+d2+d3+d4+d5)*UP+SUB
     rad_t=(d_poly+tr)*UP+SUB
     c2_2=d1*d1;c2_3=2.0*d1*d2;c2_4=2.0*d1*d3+d2*d2;c2_5=2.0*(d1*d4+d2*d3)
     ov2=(2.0*d1*d5+2.0*d2*(d4+d5)+d3*(d3+2.0*(d4+d5))+(d4+d5)*(d4+d5))*UP+SUB
     c3_3=c2_2*d1;c3_4=c2_2*d2+c2_3*d1;c3_5=c2_2*d3+c2_3*d2+c2_4*d1
     ov3=(c2_2*(d4+d5)+c2_3*(d3+d4+d5)+c2_4*(d2+d3+d4+d5)+c2_5*d_poly+ov2*d_poly)*UP+SUB
     c4_4=c3_3*d1;c4_5=c3_3*d2+c3_4*d1
     ov4=(c3_3*(d3+d4+d5)+c3_4*(d2+d3+d4+d5)+c3_5*d_poly+ov3*d_poly)*UP+SUB
     ov5=(c4_4*(d2+d3+d4+d5)+c4_5*d_poly+ov4*d_poly)*UP+SUB
     dp2=d_poly*d_poly;dp3=dp2*d_poly
     rem_trig_p=(TRIG_DD_ERR*(1.0+d_poly+0.5*dp2+INV6_UP*dp3+INV24_UP*dp2*dp2+INV120_UP*dp3*dp2)+INV720_UP*dp3*dp3)*UP+SUB
     t1=t_hi[0];t2=t_hi[1];t3=t_hi[2];t4=t_hi[3];t5=t_hi[4]
     t1t1=t1*t1;t1t2=t1*t2;t2t2=t2*t2
     q[0]=t1t1;q[1]=2.0*t1t2;q[2]=t2t2
     q[3:6]=(2.0*t1)*t_hi[2:5];q[6]=0.0;q[4:7]+=(2.0*t2)*t_hi[2:5]
     q[7:11]=(2.0*t1)*t_hi[5:9];q[11]=0.0;q[8:12]+=(2.0*t2)*t_hi[5:9]
     p2sq0=t3*t3;p2sq1=2.0*t3*t4;p2sq2=2.0*t3*t5+t4*t4;p2sq3=2.0*t4*t5;p2sq4=t5*t5
     q[7]+=p2sq0;q[8]+=p2sq1;q[9]+=p2sq2;q[10]+=p2sq3;q[11]+=p2sq4
     q[12:17]=(2.0*t1)*t_hi[9:14];q[17]=0.0;q[13:18]+=(2.0*t2)*t_hi[9:14]
     q[12:16]+=(2.0*t3)*t_hi[5:9];q[13:17]+=(2.0*t4)*t_hi[5:9];q[14:18]+=(2.0*t5)*t_hi[5:9]
     c[0]=t1t1*t1;c[1]=3.0*t1t1*t2;c[2]=3.0*t1*t2t2;c[3]=t2t2*t2
     c[4:7]=(3.0*q[0])*t_hi[2:5];c[7]=0.0;c[8]=0.0
     c[5:8]+=(3.0*q[1])*t_hi[2:5];c[6:9]+=(3.0*q[2])*t_hi[2:5]
     c[9:13]=(3.0*q[0])*t_hi[5:9];c[13]=0.0;c[14]=0.0
     c[10:14]+=(3.0*q[1])*t_hi[5:9];c[11:15]+=(3.0*q[2])*t_hi[5:9]
     t1_3=3.0*t1;t2_3=3.0*t2
     c[9]+=t1_3*p2sq0;c[10]+=t1_3*p2sq1+t2_3*p2sq0;c[11]+=t1_3*p2sq2+t2_3*p2sq1
     c[12]+=t1_3*p2sq3+t2_3*p2sq2;c[13]+=t1_3*p2sq4+t2_3*p2sq3;c[14]+=t2_3*p2sq4
     f[0]=t1t1*t1t1;f[1]=4.0*t1t1*t1t2;f[2]=6.0*t1t1*t2t2;f[3]=4.0*t1t2*t2t2;f[4]=t2t2*t2t2
     f[5:8]=(4.0*c[0])*t_hi[2:5];f[8]=0.0;f[9]=0.0;f[10]=0.0
     f[6:9]+=(4.0*c[1])*t_hi[2:5];f[7:10]+=(4.0*c[2])*t_hi[2:5];f[8:11]+=(4.0*c[3])*t_hi[2:5]
     g[0]=f[0]*t1;g[1]=5.0*c[0]*t1*t2;g[2]=10.0*t1t1*t1*t2t2
     g[3]=10.0*t1t1*t2*t2t2;g[4]=5.0*t1*t2t2*t2t2;g[5]=f[4]*t2
     s0_hh,s0_hl=split_val(s0h);c0_hh,c0_hl=split_val(c0h)
     ct_hi=(-s0)*t_hi[0:14]
     ct_hi[2:14]-=(0.5*c0_t)*q[0:12]
     ct_hi[5:14]+=(INV6_FL*s0)*c[0:9]
     ct_hi[9:14]+=(INV24_FL*c0_t)*f[0:5]
     abs_s0=np.abs(s0);abs_c0=np.abs(c0_t)
     sin_xi_bnd=np.minimum(1.0,abs_s0+rad_t+TRIG_DD_ERR)
     cos_d5=(abs_s0*d5+0.5*abs_c0*(c2_5+ov2)+INV6_UP*abs_s0*(c3_5+ov3)+INV24_UP*abs_c0*(c4_5+ov4)+INV120_UP*abs_s0*(c4_4*d1+ov5))
     poly_hi_s=d2+d3+d4+d5+c2_2+c2_3+c2_4+c2_5+c3_3+c3_4+c3_5+c4_4+c4_5+c4_4*d1
     poly_d=d1+poly_hi_s
     cos_poly_err=(cos_d5+rem_trig_p+96.0*U*poly_d+1e-29)*UP+SUB
     cos_rem=(sin_xi_bnd*tr+cos_poly_err)*UP+SUB
     kc0h,kc0l=dd_mul_ps(k0h,k0_hh,k0_hl,k0l,c0h,c0_hh,c0_hl,c0l);kc0=kc0h
     kc_hi=k0h*ct_hi
     kc_hi[0]+=dk*c0_t;kc_hi[2:4]+=dk*ct_hi[0:2];kc_hi[5:8]+=dk*ct_hi[2:5];kc_hi[9:13]+=dk*ct_hi[5:9]
     kc_ho=dk*np.abs(ct_hi[9:14]).sum(axis=0)
     kc_fl=96.0*U*((k0h+dk)*poly_d+dk)+1e-29
     kc_rem=(kc_ho+(k0h+dk)*cos_rem+kc_fl)*UP+SUB
     abs_kc=np.abs(kc_hi)
     kc1s=abs_kc[0:2].sum(axis=0);kc2s=abs_kc[2:5].sum(axis=0)
     kc3s=abs_kc[5:9].sum(axis=0);kc4s=abs_kc[9:14].sum(axis=0)
     dc_rem_o=(np.abs(kc0l)+kc3s+kc4s+kc_ho+(k0h+dk)*cos_poly_err+kc_fl)*UP+SUB
     dc_rem_v=(dc_rem_o+(k0h+dk)*sin_xi_bnd*tr)*UP+SUB
     kc0_hh,kc0_hl=split_val(kc0h);vt0_hh,vt0_hl=split_val(vt0h)
     pr0h,pr0l=dd_mul_ps(kc0h,kc0_hh,kc0_hl,kc0l,vt0h,vt0_hh,vt0_hl,vt0l);vt0=vt0h
     pr_hi=kc0*vt_hi+kc_hi*vt0
     pr_hi[2:4]+=kc_hi[0]*vt_hi[0:2];pr_hi[3:5]+=kc_hi[1]*vt_hi[0:2]
     pr_hi[5:8]+=kc_hi[0]*vt_hi[2:5];pr_hi[6:9]+=kc_hi[1]*vt_hi[2:5]
     pr_hi[5:8]+=vt_hi[0]*kc_hi[2:5];pr_hi[6:9]+=vt_hi[1]*kc_hi[2:5]
     pr_hi[9:13]+=kc_hi[0]*vt_hi[5:9];pr_hi[10:14]+=kc_hi[1]*vt_hi[5:9]
     pr_hi[9:13]+=vt_hi[0]*kc_hi[5:9];pr_hi[10:14]+=vt_hi[1]*kc_hi[5:9]
     pr_hi[9:12]+=kc_hi[2]*vt_hi[2:5];pr_hi[10:13]+=kc_hi[3]*vt_hi[2:5];pr_hi[11:14]+=kc_hi[4]*vt_hi[2:5]
     abs_vt=np.abs(vt_hi)
     vt1s=abs_vt[0:2].sum(axis=0);vt2s=abs_vt[2:5].sum(axis=0)
     vt3s=abs_vt[5:9].sum(axis=0);vt4s=abs_vt[9:14].sum(axis=0)
     prod_ho=(kc1s*vt4s+kc2s*(vt3s+vt4s)+kc3s*(vt2s+vt3s+vt4s)+kc4s*(vt1s+vt2s+vt3s+vt4s))*UP
     vt_poly_s=vt1s+vt2s+vt3s+vt4s;kc_poly_s=kc1s+kc2s+kc3s+kc4s
     vt_tot=(np.abs(vt0h)+np.abs(vt0l)+vt_poly_s)*UP+SUB
     vp_poly_s=np.abs(vp_hi).sum(axis=0)
     vp0h_n,vp0l_n=dd_add(vp0h,vp0l,pr0h,pr0l);vp_hi_n=vp_hi+pr_hi
     vt0h_n,vt0l_n=dd_add(vt0h,vt0l,vp0h_n,vp0l_n);vt_hi_n=vt_hi+vp_hi_n
     vpn_poly_s=np.abs(vp_hi_n).sum(axis=0)
     vp_fl=96.0*U*(vp_poly_s+np.abs(kc0)*vt_poly_s+kc_poly_s*vt_tot)+1e-29*(np.abs(vp0h)+np.abs(vt0h)+1.0)
     vt_fl=32.0*U*(vt_poly_s+vpn_poly_s)+1e-29*(np.abs(vt0h)+np.abs(vp0h_n)+1.0)
     abs_vsx=np.abs(vsx);vs1_x=abs_vsx[0:2].sum(axis=0);vs2_x=abs_vsx[2:5].sum(axis=0)
     vs_x_all=vs1_x+vs2_x
     v_quad_err=(((kc1s*vs2_x+kc2s*vs_x_all)+dc_rem_v*(np.abs(vq1)+vs_x_all))*vr1+(kc1s+kc2s+dc_rem_v)*np.abs(vq2)*vr2)*UP+SUB
     q_vp=(prod_ho+kc_rem*vt_tot+v_quad_err+vp_fl)*UP+SUB
     q_vt=vt_fl*UP+SUB
     one_p_kc=1.0+kc0
     w0x=one_p_kc*vq1+vq2;w0y=kc0*vq1+vq2
     wsx=one_p_kc*vsx+vsy;wsy=kc0*vsx+vsy
     wsx[0]+=kc_hi[0]*vq1;wsy[0]+=kc_hi[0]*vq1
     wsx[1]+=kc_hi[1]*vq1;wsy[1]+=kc_hi[1]*vq1
     dk_v0=kc_hi[0]*vsx[0]+kc_hi[2]*vq1
     dk_v1=kc_hi[0]*vsx[1]+kc_hi[1]*vsx[0]+kc_hi[3]*vq1
     dk_v2=kc_hi[1]*vsx[1]+kc_hi[4]*vq1
     wsx[2]+=dk_v0;wsy[2]+=dk_v0
     wsx[3]+=dk_v1;wsy[3]+=dk_v1
     wsx[4]+=dk_v2;wsy[4]+=dk_v2
     u2x=(-one_p_kc*vq2+vq1)*vr2;u2y=(-kc0*vq2+vq1)*vr2
     L_v=np.sqrt(w0x*w0x+w0y*w0y)
     inv_Lv=np.where(L_v>0.0,1.0/np.where(L_v>0.0,L_v,1.0),0.0)
     nq1=w0x*inv_Lv;nq2=w0y*inv_Lv
     nvsx=wsx*inv_Lv;nvsy=wsy*inv_Lv
     sv_lo=(nq1*nq1+nq2*nq2)*DN
     vs_l1=abs_vsx.sum(axis=0)+np.abs(vsy).sum(axis=0)
     f_v_err=(48.0*U*((np.abs(one_p_kc)+1.0)*(1.0+vs_l1)+(kc1s+kc2s)*(1.0+vs_x_all))*vr1+24.0*U*(np.abs(one_p_kc)+1.0)*vr2+SUB)*UP
     nq_l1=np.abs(nq1)+np.abs(nq2)
     s_dot_v=4.0*U*nq_l1*(np.abs(nvsx).sum(axis=0)+np.abs(nvsy).sum(axis=0))+SUB
     sig1_v=(np.abs(nq1*nvsx+nq2*nvsy).sum(axis=0)+s_dot_v)*UP+SUB
     sig2_v=(np.abs(-nq2*nvsx+nq1*nvsy).sum(axis=0)+s_dot_v)*UP+SUB
     denom_v=(sv_lo-sig1_v)*DN
     u2_dot_v=4.0*U*nq_l1*(np.abs(u2x)+np.abs(u2y))+SUB
     safe_dv=np.where(denom_v>0.5,denom_v,1.0)
     safe_sv=np.where(sv_lo>0.5,sv_lo,1.0)
     d_par_v=(np.abs(nq1*u2x+nq2*u2y)+np.abs(nq1+nq2)*q_vp+np.abs(nq1)*q_vt+nq_l1*f_v_err+u2_dot_v)*UP+SUB
     d_prp_v=(np.abs(-nq2*u2x+nq1*u2y)+np.abs(-nq2+nq1)*q_vp+np.abs(nq2)*q_vt+nq_l1*f_v_err+u2_dot_v)*UP+SUB
     alpha_v=(d_par_v/safe_dv)*UP+SUB
     vr1=(L_v*vr1+alpha_v)*UP+SUB
     vr2=((d_prp_v+alpha_v*sig2_v)/safe_sv)*UP+SUB
     vq1,vq2,vsx,vsy=nq1,nq2,nvsx,nvsy
     vt0h,vt0l,vt_hi=vt0h_n,vt0l_n,vt_hi_n;vp0h,vp0l,vp_hi=vp0h_n,vp0l_n,vp_hi_n
     vtr_n=((np.abs(vq1)+np.abs(vsx).sum(axis=0))*vr1+np.abs(vq2)*vr2)*UP+SUB
     rad_vt_n=(np.abs(vt0l)+np.abs(vt_hi).sum(axis=0)+vtr_n)*UP+SUB
     vt_hi_bnd=np.nextafter(vt0h+rad_vt_n,np.inf)
     bad_v=(~np.isfinite(vt_hi_bnd))|(~np.isfinite(denom_v))|(~np.isfinite(sv_lo))|(denom_v<=0.5)|(sv_lo<=0.5)|(~np.isfinite(L_v))|(L_v<=0.0)
     killed=alive&(~bad_v)&(vt_hi_bnd<=0.0)
     indet=alive&(~killed)&(bad_v|(rad_t>0.05)|(vtr_n>1e4))
     any_kill=bool(np.any(killed));any_indet=bool(np.any(indet))
     if any_kill:
      if(step+1)>max_k_used:max_k_used=step+1
      if probe_only:
       for ii in np.flatnonzero(killed).tolist():
        probe_kill[b0+int(cur_idx[ii])]=step+1
      if kill_log is not None:
       for ii in np.flatnonzero(killed).tolist():
        kill_log[int(cur_idx[ii])]=step+1
     if any_indet:undec.append((cur_idx[indet],max_sk[indet],max_sp[indet]))
     if any_kill or any_indet:
      dead_now=killed|indet
      alive[dead_now]=False
      n_dead+=int(np.count_nonzero(dead_now))
      if n_dead>=m:
       break
      if n_dead>=max(4,m>>3):
       keep=alive
       cur_idx=cur_idx[keep]
       k0h,k0l,k0_hh,k0_hl,dk=k0h[keep],k0l[keep],k0_hh[keep],k0_hl[keep],dk[keep]
       p0h,p0l,t0h,t0l=p0h[keep],p0l[keep],t0h[keep],t0l[keep]
       p_hi,t_hi=p_hi[:,keep],t_hi[:,keep]
       q,c,f,g=q[:,keep],c[:,keep],f[:,keep],g[:,keep]
       q1,q2,osx,osy,r1,r2=q1[keep],q2[keep],osx[:,keep],osy[:,keep],r1[keep],r2[keep]
       vt0h,vt0l,vp0h,vp0l=vt0h[keep],vt0l[keep],vp0h[keep],vp0l[keep]
       vt_hi,vp_hi=vt_hi[:,keep],vp_hi[:,keep]
       vq1,vq2,vsx,vsy,vr1,vr2=vq1[keep],vq2[keep],vsx[:,keep],vsy[:,keep],vr1[keep],vr2[keep]
       s0h,s0l,s0_hh,s0_hl,c0h,c0l,c0_hh,c0_hl,s0,c0_t,kc0=(s0h[keep],s0l[keep],s0_hh[keep],s0_hl[keep],c0h[keep],c0l[keep],c0_hh[keep],c0_hl[keep],s0[keep],c0_t[keep],kc0[keep],)
       kc_hi=kc_hi[:,keep]
       abs_s0,abs_c0,tr,d1,poly_hi_s,ov2,ov3,ov4,ov5,rem_trig_p,dc_rem_o,kc1s,kc2s,one_p_kc=(abs_s0[keep],abs_c0[keep],tr[keep],d1[keep],poly_hi_s[keep],ov2[keep],ov3[keep],ov4[keep],ov5[keep],rem_trig_p[keep],dc_rem_o[keep],kc1s[keep],kc2s[keep],one_p_kc[keep],)
       max_sk,max_sp=max_sk[keep],max_sp[keep]
       alive=np.ones(len(cur_idx),dtype=bool);n_dead=0
      else:
       t0h[dead_now]=PI_HI;t0l[dead_now]=PI_LO;p0h[dead_now]=0.0;p0l[dead_now]=0.0
       t_hi[:,dead_now]=0.0;p_hi[:,dead_now]=0.0
       q1[dead_now]=1.0;q2[dead_now]=0.0;osx[:,dead_now]=0.0;osy[:,dead_now]=0.0
       r1[dead_now]=0.0;r2[dead_now]=0.0
       vt0h[dead_now]=0.0;vt0l[dead_now]=0.0;vp0h[dead_now]=0.0;vp0l[dead_now]=0.0
       vt_hi[:,dead_now]=0.0;vp_hi[:,dead_now]=0.0
       vq1[dead_now]=1.0;vq2[dead_now]=0.0;vsx[:,dead_now]=0.0;vsy[:,dead_now]=0.0
       vr1[dead_now]=0.0;vr2[dead_now]=0.0
       s0h[dead_now]=0.0;s0l[dead_now]=0.0;s0[dead_now]=0.0;s0_hh[dead_now]=0.0;s0_hl[dead_now]=0.0
       tr[dead_now]=0.0;q[:,dead_now]=0.0;c[:,dead_now]=0.0;f[:,dead_now]=0.0;g[:,dead_now]=0.0
       d1[dead_now]=0.0;poly_hi_s[dead_now]=0.0;ov2[dead_now]=0.0;ov3[dead_now]=0.0;ov4[dead_now]=0.0;ov5[dead_now]=0.0
       rem_trig_p[dead_now]=0.0;dc_rem_o[dead_now]=0.0;kc1s[dead_now]=0.0;kc2s[dead_now]=0.0
       kc_hi[:,dead_now]=0.0
     big=np.maximum(np.abs(vt0h),np.abs(vp0h))>1e6
     if np.any(big):
      inv_s=np.where(big,2.0**-20,1.0)
      vt0h*=inv_s;vt0l*=inv_s;vp0h*=inv_s;vp0l*=inv_s
      vt_hi*=inv_s;vp_hi*=inv_s;vr1*=inv_s;vr2*=inv_s
     st_hi=c0_t*t_hi
     st_hi[2:]-=(0.5*s0)*q
     st_hi[5:]-=(INV6_FL*c0_t)*c
     st_hi[9:]+=(INV24_FL*s0)*f
     st_hi[14:]+=(INV120_FL*c0_t)*g
     sin_rem_poly=(0.5*abs_s0*ov2+INV6_UP*abs_c0*ov3+INV24_UP*abs_s0*ov4+INV120_UP*abs_c0*ov5+rem_trig_p+0.5*tr*tr+4.0*U*d1+96.0*U*poly_hi_s+1e-29)*UP+SUB
     ks0h,ks0l=dd_mul_ps(k0h,k0_hh,k0_hl,k0l,s0h,s0_hh,s0_hl,s0l)
     ks_hi=k0h*st_hi
     ks_hi[0]+=dk*s0;ks_hi[2:4]+=dk*st_hi[0:2];ks_hi[5:8]+=dk*st_hi[2:5]
     ks_hi[9:13]+=dk*st_hi[5:9];ks_hi[14:19]+=dk*st_hi[9:14]
     ks_ho=dk*np.abs(st_hi[14:20]).sum(axis=0)
     abs_p=np.abs(p_hi);p1_s=abs_p[0:2].sum(axis=0);p_hi_s=abs_p[2:].sum(axis=0)
     t_hi_s=np.abs(t_hi[2:]).sum(axis=0)
     p0h_n,p0l_n=dd_add(p0h,p0l,ks0h,ks0l);p_hi_n=p_hi+ks_hi
     t0_raw_h,t0_raw_l=dd_add(t0h,t0l,p0h_n,p0l_n);t_hi_n=t_hi+p_hi_n
     if np.all((t0_raw_h>=0.0)&(t0_raw_h<2.0*TPI_HI)):
      wrap1=t0_raw_h>=TPI_HI
      if np.any(wrap1):
       t0h_n,t0l_n=dd_sub(t0_raw_h,t0_raw_l,np.where(wrap1,TPI_HI,0.0),np.where(wrap1,TPI_LO,0.0))
      else:
       t0h_n,t0l_n=t0_raw_h,t0_raw_l
      qw_abs=1.0
     else:
      q_wrap=np.floor(t0_raw_h/TPI_HI)
      qw_h,qw_l=split_val(q_wrap)
      wh1,wl1=two_prod_ps(q_wrap,qw_h,qw_l,TPI_HI,tpi_hh,tpi_hl)
      wh2,wl2=two_prod_ps(q_wrap,qw_h,qw_l,TPI_LO,tpi_lh,tpi_ll)
      sub_h,sub_l=dd_add(wh1,wl1,wh2,wl2)
      t0h_n,t0l_n=dd_sub(t0_raw_h,t0_raw_l,sub_h,sub_l)
      qw_abs=np.abs(q_wrap)
     neg_w=t0h_n<0.0
     if np.any(neg_w):t0h_n,t0l_n=dd_add(t0h_n,t0l_n,np.where(neg_w,TPI_HI,0.0),np.where(neg_w,TPI_LO,0.0))
     pos_w=t0h_n>TPI_HI
     if np.any(pos_w):t0h_n,t0l_n=dd_sub(t0h_n,t0l_n,np.where(pos_w,TPI_HI,0.0),np.where(pos_w,TPI_LO,0.0))
     abs_pn=np.abs(p_hi_n);pn1_s=abs_pn[0:2].sum(axis=0);pn_hi_s=abs_pn[2:].sum(axis=0)
     p_fl=8.0*U*(p1_s+(k0h+dk)*d1+dk)+96.0*U*(p_hi_s+(k0h+dk)*poly_hi_s)+1e-29
     t_fl=4.0*U*(d1+pn1_s)+32.0*U*(t_hi_s+pn_hi_s)+(qw_abs+2.0)*1e-29
     abs_osx=np.abs(osx);os1_x=abs_osx[0:2].sum(axis=0);os2_x=abs_osx[2:5].sum(axis=0)
     os_x_tot=os1_x+os2_x
     o_quad_err=(((kc1s*os2_x+kc2s*os_x_tot)+dc_rem_o*(np.abs(q1)+os_x_tot))*r1+(kc1s+kc2s+dc_rem_o)*np.abs(q2)*r2)*UP+SUB
     q_p=(ks_ho+(k0h+dk)*sin_rem_poly+o_quad_err+p_fl)*UP+SUB
     q_t=t_fl*UP+SUB
     ow0x=one_p_kc*q1+q2;ow0y=kc0*q1+q2
     owsx=one_p_kc*osx+osy;owsy=kc0*osx+osy
     owsx[0]+=kc_hi[0]*q1;owsy[0]+=kc_hi[0]*q1
     owsx[1]+=kc_hi[1]*q1;owsy[1]+=kc_hi[1]*q1
     dk_o0=kc_hi[0]*osx[0]+kc_hi[2]*q1
     dk_o1=kc_hi[0]*osx[1]+kc_hi[1]*osx[0]+kc_hi[3]*q1
     dk_o2=kc_hi[1]*osx[1]+kc_hi[4]*q1
     owsx[2]+=dk_o0;owsy[2]+=dk_o0
     owsx[3]+=dk_o1;owsy[3]+=dk_o1
     owsx[4]+=dk_o2;owsy[4]+=dk_o2
     ou2x=(-one_p_kc*q2+q1)*r2;ou2y=(-kc0*q2+q1)*r2
     L_o=np.sqrt(ow0x*ow0x+ow0y*ow0y)
     inv_Lo=np.where(L_o>0.0,1.0/np.where(L_o>0.0,L_o,1.0),0.0)
     mq1=ow0x*inv_Lo;mq2=ow0y*inv_Lo
     nosx=owsx*inv_Lo;nosy=owsy*inv_Lo
     so_lo=(mq1*mq1+mq2*mq2)*DN
     os_l1=abs_osx.sum(axis=0)+np.abs(osy).sum(axis=0)
     f_o_err=(48.0*U*((np.abs(one_p_kc)+1.0)*(1.0+os_l1)+(kc1s+kc2s)*(1.0+os_x_tot))*r1+24.0*U*(np.abs(one_p_kc)+1.0)*r2+SUB)*UP
     mq_l1=np.abs(mq1)+np.abs(mq2)
     s_dot_o=4.0*U*mq_l1*(np.abs(nosx).sum(axis=0)+np.abs(nosy).sum(axis=0))+SUB
     sig1_o=(np.abs(mq1*nosx+mq2*nosy).sum(axis=0)+s_dot_o)*UP+SUB
     sig2_o=(np.abs(-mq2*nosx+mq1*nosy).sum(axis=0)+s_dot_o)*UP+SUB
     denom_o=(so_lo-sig1_o)*DN
     bad_o=alive&((~np.isfinite(denom_o))|(~np.isfinite(so_lo))|(denom_o<=0.5)|(so_lo<=0.5)|(~np.isfinite(L_o))|(L_o<=0.0))
     if bool(np.any(bad_o)):
      undec.append((cur_idx[bad_o],max_sk[bad_o],max_sp[bad_o]))
      alive[bad_o]=False
      n_dead+=int(np.count_nonzero(bad_o))
      if n_dead>=m:
       break
      mq1=np.where(bad_o,1.0,mq1);mq2=np.where(bad_o,0.0,mq2)
      nosx[:,bad_o]=0.0;nosy[:,bad_o]=0.0
      denom_o=np.where(bad_o,1.0,denom_o);so_lo=np.where(bad_o,1.0,so_lo)
      t0h_n=np.where(bad_o,PI_HI,t0h_n);t0l_n=np.where(bad_o,PI_LO,t0l_n)
      p0h_n=np.where(bad_o,0.0,p0h_n);p0l_n=np.where(bad_o,0.0,p0l_n)
      t_hi_n[:,bad_o]=0.0;p_hi_n[:,bad_o]=0.0
      r1=np.where(bad_o,0.0,r1);r2=np.where(bad_o,0.0,r2)
      vt0h=np.where(bad_o,0.0,vt0h);vt0l=np.where(bad_o,0.0,vt0l)
      vp0h=np.where(bad_o,0.0,vp0h);vp0l=np.where(bad_o,0.0,vp0l)
      vt_hi[:,bad_o]=0.0;vp_hi[:,bad_o]=0.0
      vr1=np.where(bad_o,0.0,vr1);vr2=np.where(bad_o,0.0,vr2)
     u2_dot_o=4.0*U*mq_l1*(np.abs(ou2x)+np.abs(ou2y))+SUB
     d_par_o=(np.abs(mq1*ou2x+mq2*ou2y)+np.abs(mq1+mq2)*q_p+np.abs(mq1)*q_t+mq_l1*f_o_err+u2_dot_o)*UP+SUB
     d_prp_o=(np.abs(-mq2*ou2x+mq1*ou2y)+np.abs(-mq2+mq1)*q_p+np.abs(mq2)*q_t+mq_l1*f_o_err+u2_dot_o)*UP+SUB
     alpha_o=(d_par_o/denom_o)*UP+SUB
     r1=(L_o*r1+alpha_o)*UP+SUB
     r2=((d_prp_o+alpha_o*sig2_o)/so_lo)*UP+SUB
     q1,q2,osx,osy=mq1,mq2,nosx,nosy
     p0h,p0l,p_hi=p0h_n,p0l_n,p_hi_n
     t0h,t0l,t_hi=t0h_n,t0l_n,t_hi_n
     abs_t_n=np.abs(t_hi_n)
     max_sk=np.maximum(max_sk,abs_t_n[0]+abs_t_n[2]+abs_t_n[5]+abs_t_n[9])
     max_sp=np.maximum(max_sp,abs_t_n[1]+abs_t_n[4]+abs_t_n[8]+abs_t_n[13])
    else:
     if np.any(alive):
      undec.append((cur_idx[alive],max_sk[alive],max_sp[alive]))
   if undec:
    if probe_only:
     for x0,x1,x2 in undec:
      probe_undec.extend((b0+x0).tolist())
      probe_undec_sk.extend(x1.tolist())
      probe_undec_sp.extend(x2.tolist())
    else:
     rem=np.concatenate([x[0]for x in undec])
     sk=np.concatenate([x[1]for x in undec]);sp=np.concatenate([x[2]for x in undec])
     rkl,rkh,rpl,rph=kl[rem],kh[rem],pl[rem],ph[rem]
     both=(sk>0.0)&(sp>0.0)&(sk>=0.3*sp)&(sp>=0.3*sk)
     only_k=(~both)&np.where((sk==0.0)&(sp==0.0),(rkh-rkl)>=(rph-rpl),sk>=sp)
     only_p=(~both)&(~only_k)
     if np.any(both):
      km=0.5*(rkl[both]+rkh[both]);pm=0.5*(rpl[both]+rph[both])
      if np.any((km<=rkl[both])|(km>=rkh[both])):raise RuntimeError("K underflow")
      if np.any((pm<=rpl[both])|(pm>=rph[both])):raise RuntimeError("p underflow")
      bkl,bkh,bpl,bph=rkl[both],rkh[both],rpl[both],rph[both]
      next_kl.extend([bkl,km,bkl,km]);next_kh.extend([km,bkh,km,bkh])
      next_pl.extend([bpl,bpl,pm,pm]);next_ph.extend([pm,pm,bph,bph])
     if np.any(only_k):
      km=0.5*(rkl[only_k]+rkh[only_k])
      if np.any((km<=rkl[only_k])|(km>=rkh[only_k])):raise RuntimeError("K underflow")
      next_kl.extend([rkl[only_k],km]);next_kh.extend([km,rkh[only_k]])
      next_pl.extend([rpl[only_k],rpl[only_k]]);next_ph.extend([rph[only_k],rph[only_k]])
     if np.any(only_p):
      pm=0.5*(rpl[only_p]+rph[only_p])
      if np.any((pm<=rpl[only_p])|(pm>=rph[only_p])):raise RuntimeError("p underflow")
      next_kl.extend([rkl[only_p],rkl[only_p]]);next_kh.extend([rkh[only_p],rkh[only_p]])
      next_pl.extend([rpl[only_p],pm]);next_ph.extend([pm,rph[only_p]])
  if probe_only:
   if probe_out is not None:
    probe_out["kill_step"]=probe_kill
    probe_out["undec"]=np.asarray(probe_undec,dtype=np.int64)
    probe_out["undec_sk"]=np.asarray(probe_undec_sk,dtype=np.float64)
    probe_out["undec_sp"]=np.asarray(probe_undec_sp,dtype=np.float64)
    probe_out["max_k"]=max_k_used
   return 0
  n_next=sum(len(x)for x in next_kl)
  print(f"Stage-3 PF2-TM5 depth={depth:2d}: in={n_lvl:6d} -> split={n_next:6d}, max_k={max_k_used:5d}, dt={time.time()-t_lvl:.2f}s",file=sys.stderr,flush=True)
  if next_kl:
   cur_kl=np.concatenate(next_kl);cur_kh=np.concatenate(next_kh)
   cur_pl=np.concatenate(next_pl);cur_ph=np.concatenate(next_ph);depth+=1
  else:
   break
 print(f"Stage-3 PF2-TM5 DONE: boxes={total_boxes}, max_d={depth}, max_k={max_k_used}, time={time.time()-t_start:.2f}s",file=sys.stderr,flush=True)
 if stats is not None:
  stats["boxes"]=total_boxes
  stats["max_d"]=depth
  stats["max_k"]=max_k_used
  stats["time"]=time.time()-t_start
 return total_boxes
def build_graded_p_edges(p_lo,p_hi,pc,min_hw,core_n,ratio=2.0,bins_per_shell=20):
 c_lo=max(p_lo,pc-min_hw)
 c_hi=min(p_hi,pc+min_hw)
 edges_l=[]
 cur=c_lo;hw=min_hw
 while cur>p_lo:
  nxt=max(p_lo,pc-hw*ratio)
  n_b=max(3,int(math.ceil(bins_per_shell*(cur-nxt)/(hw*(ratio-1.0)))))
  edges_l.append(np.linspace(nxt,cur,n_b+1)[:-1])
  cur=nxt;hw*=ratio
 edges_l.reverse()
 core=np.linspace(c_lo,c_hi,core_n+1)if c_hi>c_lo else np.array([c_lo])
 edges_r=[]
 cur=c_hi;hw=min_hw
 while cur<p_hi:
  nxt=min(p_hi,pc+hw*ratio)
  n_b=max(3,int(math.ceil(bins_per_shell*(nxt-cur)/(hw*(ratio-1.0)))))
  edges_r.append(np.linspace(cur,nxt,n_b+1)[1:])
  cur=nxt;hw*=ratio
 all_e=np.concatenate(edges_l+[core]+edges_r)
 all_e[0]=p_lo;all_e[-1]=p_hi
 check(bool(np.all(all_e[1:]>all_e[:-1])),"graded_p_edges strict increase")
 return all_e
def build_one_sided_edges(p_lo,p_hi,anchor,d0,ratio=2.0,bins_per_shell=20):
 edges=[]
 if anchor==p_hi:
  cur=p_hi;dist=d0
  while cur>p_lo:
   nxt=max(p_lo,p_hi-(dist*ratio-d0))
   n_b=max(3,int(math.ceil(bins_per_shell*(cur-nxt)/(dist*(ratio-1.0)))))
   edges.append(np.linspace(nxt,cur,n_b+1)[:-1])
   cur=nxt;dist*=ratio
  edges.reverse()
  all_e=np.concatenate(edges+[np.array([p_hi])])
 else:
  cur=p_lo;dist=d0
  edges.append(np.array([p_lo]))
  while cur<p_hi:
   nxt=min(p_hi,p_lo+(dist*ratio-d0))
   n_b=max(3,int(math.ceil(bins_per_shell*(nxt-cur)/(dist*(ratio-1.0)))))
   edges.append(np.linspace(cur,nxt,n_b+1)[1:])
   cur=nxt;dist*=ratio
  all_e=np.concatenate(edges)
 all_e[0]=p_lo;all_e[-1]=p_hi
 check(bool(np.all(all_e[1:]>all_e[:-1])),"one_sided_edges strict increase")
 return all_e
K_REF=0.971650
K_TARGET_STR='0.971642'
K_LOWER_STR="0.9716"
PT_IN_LO=2.544
PT_IN_HI=2.547
PT_C=2.545188762387113
K_MID_EXPECT=Fraction(32621619,33554432)
BATCH_SIZE=2400
SCALAR_THRESHOLD=12
SLAB_PAYLOAD=[{'M':25,'k_lo_num':32602894,'k_hi_num':32602995,'p_lo_num':85401692,'p_hi_num':85403035,'bsp':'c-pO3OOnMP2)t6?gAMmT&8zr>Mleol7Ad15Gz~<es!%|m;TikuTH*!Jgg4u(lB@|1WuW~zkPvNph0DHIYH}<TgvW^{K`4SP9HDH$Y1>bD3)ozbJ06&#peh3#5C|a8WQ=nf=K}9lY9xyU3creV?AgHq@Q?Gzf>%J<*U8z;-4{0g_xzXRV)=e~{vMWh?O^>*-(Eh@Q_y)mFO$8<#(2WgRLWR_Fg`c6S8)fX<3xZ>L^^^dY43hntBv^{OspY#lZ&lnIE$s*of`9MU~{mvQx-PjR5Wt9ta?d#N0G(@-MtHZc4F+H)Y%oL)=JbTv07><s2RK<xOAX8mn+Q}!3=&XpDD7~nklC}_`d?%NT6^hxg336P{gnbzI~_*dfoi3V92OS<fP`js*}&zc9p$vNsz^rmYGC4?S!`yrnLobemNJ9c7MkPz}@6~OOQu;UND_wv?Lj+A}(#VJ0R3TMzxl8mg)J!_t$;g@}yrW@9(Ul8>>4q?v)T5@x5zv2ldpxru|mdf`x|q*se`J$z?)awA!GCP`7ryXu3TB`e!IxPGuq^DK_}uqx|ncH=X3d(K2a-|Jy36rl=}TjUSTra9I','hints':'c-rlic{r5syTA=*27?(U%Ls#%Z6a$(S;kJbFk#5PL|GzJSu*xY(PE3xL}Y2~jD0Pn&@x1P?MwDu`Rcs%`<?IioOAuoU*|g4IoIWLU(b6#&wby|{k-pUz1My3a9ItIdDRt{KaXOqc`wChQ3<_;@oXH;tqKzGz`g9GUqRAYdNR_dx+*Xqsg{aX@!Xzu6|N(tJR*YAsdpYOFQTUXYDk*`x(U-S!L&*z9~3y`63V?FL;Glr<iWk~YbB#^U<oOgkIIN&W?sYbh`H7zM!uteF*5KzJ~Bl?v(bDAJ2Qk!k<3?2?iWv;5OjHx60cWX9{$H#_e{S$G|;nD{ZYI)cvQz(G+paLCk+YWC-B^;DwX6%^fvBN!c<l{^L=tpQjzQ7O3{j|{2|qPKlO{3XPVWW{F|oc#bQgl1d|^@gfDH<S4S@TB>8xr7Wj5Mjr2$!lXKnv*PDRtvS!{nkK5xigT|`POUv{fPStyA`YJ!E3sjn~T+opO?R(T~!DAP7edzoMHTMe|d}Tu>dP$`NUty>&+ur=^<m8%bQvD<gKd#Zi6^VG0%}zrC2}1d3JX^n6%u}fUaDgt}jFTfU$W$bj3p|*6LX?k{z$b94^@R>Ou8<|eJ5peX<E?&GVrE;&l*!&1!ILs*HG~1w6lA_@zHPQ?vSF~Uv7xjnzRmJuV|QSWvUlT8^&OUt-ucS|bX~5m`+U!xe<A`Oi+NRV1#6$aSUl7OD<IDiG=^1-%sYGRxVFY^JKJ}0xIY64%?iO4>H$-V`CI-iC!NPIIq{1<tCz0c-C0jkVIaSnvo!y+$iLeIw+5+fQ7S^wwBsf2ry(@X8Na)CVp+b!?L(g0Lom|~?(o`}rmwPQ(5+MS;$HKd*Oc!&W@f$$`nCNbwnkLqOQQ)z#B*R#@XX#L<F+v|r{EiJu4e`9s>Iw7j-XL64`+U~rC5^CR<qR@WLMT(-`aBQOwV&c)`#N4$(z0uhLND1ya=1)4rgbi#Ya)=VtUx8R~Up#$b~ugHmC)(j}wVoOz~=(9#_7-&1biAys?DEiVO>LzZgeESXFM8VBC9Hh#k7|SwfhUCmbUZ%F?Rp$dS9GzRbEmpTc_>E9D{ATp?DA1~>c6;#?k4s&rtArL0c0bB5X<WBRisZ)wV2DwB<GShX21-6eFQYx>)tE!KJ(!B``+G=~!_Y=_)VT)K~3PFGTjg;ohvV61-nV7!_rv|>9m4oV-@OurE(SR;CNY=|Aoy47RP>_t-r%fD+3+~x1!11W%v_ZpPhBTqSF<OE^d!86cyK?C<FFTb2r6w->*tSI}zGo*X>^drF-rVH`;B2s_Yf5bMmA?@{|Rl#xbtFqRkABxD%Dbhc(``cky@!1uHg_rNozn>hLWDUKWL~;yxWi%;Yag#%DDm#+OJ3PG*JP>*!ldp8rp|aODl7o)Clc=E|bwuPcYAiJJ-56qAS=~#Ce>~Lw#V@q4#*sR@v^Y2DQ!-3Sm${J{baQhgj1)X8{*b=kAmzI6hgD;tdoEm`WnmXoSB6~Io~T%iEEuYAJ$X_0-O*%D<i)p791!%G`#qvhhMu3Ac#MhkJ}o@;;3X4QY}iY9%GJ^ydnHDGsObo$%M_pQwd2C{(npx)7C)b2r-u*gMcaxK)%5w9HCtZ71gPiQ<8gxJ@y(-@weCk2=by=@nI%rawXH&Y7F|5f(~=N_<)sWYggJ|^9f5Z)qw*n3bRn3AH#g2kL?%fsGVnV`>kgM3T{1S-6%VNT{%7xsXJh4)DX|un#4LBU)8so-<FE4((-3uYBOjZ>&sY#6KS=!LBdV=);$T>+8EqcF{#IGAw56iE+_NVV`PGumPLs(AF{1cp%grvk81J<yr2>(pYJCIvWb-BEIZiw~a;eEL&0t|5r9~LRCtEnBHIS^K4I!3IUlO`(=krisMb^RN7%HvhOIaK@+^siXNa8DRAYa0_Ud6si>QJEP><brh{gQ;@+1V-c#Z<-*$9-bD-@RRHGVI~dNfP^FY3-ZrS&?<Dt?24Gr+gSfeK~Y>C0pjjqhdqr9|I=q<5;<zAvS#Sf?}(DXlYBa*5dc?1;^>G`Bl8f>`GykqAgQQ=d)`UM$sA5xUE$rWz<oz+<26t!tp@PSI5}?TU!7+%fd{htw}ZcIN8uOZ*`gC{Q1N^QC+EJ&g|a#;m$nccbLs+aPAxJvxN_EIXdqsljnxN+bxPf?m8fX>-o4XK0WQXFO!rnccWT<E#1Hr1w?vxl%94dc3IKC_Q&aAi#eN%Jh9iDQBHWKY=h-WqQs~=r`J871=Ru?whvu&%*=I1qbG0OWHp&0jrnOEd0p=_v%AZPd5Q$t|FFJF@4l<}BIaYuT%u;nuG|T~<+7*Vql{egO6BCzbs5=N8xh^*hmH?tFU<68_kUONf7en{UhR~uzszsa4e@{Tw$5KqP*^W_o(2R0(bCb;(bCe=(SsoXP$(1v0n-BuV8+03u!I~~_Je5mgZF(52QDB224jIE5NrVKNF+NOf|Z4tnVE$Zfj}PN-~bG42mm-U6T^O5U>_rl8IC;i8zcY+CyEy>C?X~<At8amU``%@k&qBQeoROJK<L<U5iv<gDQRixQ&N(W7;$kiF;Nj=^ieJjb~ZQw8<GpfFL**iT25YGPF6++2$YtQl~+20)j4m9!`a}?9W2~%?p7W)?s#{+8{P$PZ)0a|hquOA;><6YnVOoKnVDN!TH`M{y1IK^zU=Ag>E-3+>FIsN>#~QttBaGpjk%$&hKiExDGYG3h?p4Wl)Um;4P8?UJ2x-i0RMpNfds<skl^5;prGL3kdV+YVnlRY%)R>wiRo$gGalq56g(_`T$WgsT$9?E)|}b;vMs;8sGZzi(q7tL-d@pO+4gs-`b%2>vsC^~Dh{N)t*o`QwWPJArMQLMLT)Z<E^I1j%5TW4&#TL=ds&-ZORCAL$)sdZGOC|dr&p&}rB|g@rB&|B)5@n6spTnUDW%CJfD|W@lgNp$6Kkp~%SwyO$OU<Y8ENT>32{-8p|=79{JlLr++1Cp-Q1jAT-`jp`~wKV#E960#3#vVnHgE6+^m%Bw7iVh&ueqq@~I`C2kQsBMtk2*e_k5s=-&GV9sk(RGR-#sZJ>)|g?nS@{YW3r9xv@Qm5-huJU@s=Lm-R8{JdcB(in=1j&^Ari2&^_O|ZazZY@qg!5eFHW3ywlE5DX!$7aTMm$nu+7S`tH#%IU37uObM#;3<u=a=WF0lft1nTeUnm4&sXxvBZ-&DGVl&BfW3`Ss0})t$Zdt<9yC)pZcv&tDKGTJZYj;_}a5t7`}rCI&bgD;GNq3Ww2xH?|pAcYmQ#(xON>54)Oz3RYVjby|>tju{N1gF}&wV5p9vs^*1@ItEy26*VPWN23e2IJ=9M7qQwJI(qut%)BfNjK|<7;V@<g8%MmgjT7F<7H?}{c=nv(c{Oz>TPIsvU^wD!@kU1K>ia_)A%kFMl!eQ(Lg^jwfq4A2t2Q=9=hfBD8>*gjceS>1ak_{zG*CICucxdi4HJce_ISY@pzU=>2b`t-B?}8(9R(R}O_fV_=4N(wCWacSXca{ye2;N^b&(ysVvE<;wXxFHkUhyF3dWhARXVRHBZ{Pf?flxBSz8>`QsY$y&Id_CkTg4MOP?mY8Mh%DdmA&<w>`~U1K)c)>su*bJNw$(8@d{MC?)L;g}Icng4cO33$yc{=VX#Ho~LJ}Wu#`LJWEbbN>54yM*6ell#I-$=~<+Vtn6G;PElTNHtA(fK|UFn73Noz)KbVrl_f2W&2Q?PYO9)SJKwi<^ijLI8=4wh+H32EzkcfN8~!pz{q*H+M}2)~XMMv&|3v>6>O}uImHN4}v!TATqrPtV%iyO^eFJ^e-ro0b-_+H%HaC5xc6WX3?ReAFP*-0^dH=4Zsq<}PeN$y!X?sguEs&i;t}LvttFNuCDa|93DAiTfRi%ZGbM94?y)Gf=CPh6cPJ0y>lOFvbI3^&-EAXm|leL+VE>>MlO;uG@O+!=H#29B~>)_;Z<(lu60N)$_A%v)#QL({saS>t3F%hY;k*Tp!DY4OsF;VxU??y&O#6(1ehZFBahuw|{4-E|`hJ+A_A)&<Z(A(jWVMJnBI59jjB0MrYEF>%>Dk3_97(xt*0d|E2hXut(#DqtLMTbR%1m7gyBKms=6R!Ar*}LKGtZc1t7Pt$hCML$lCZ@mu*e_`Nm>B8nXsap8OG}6ep^u`txw%n1d}v`&DLLhHz$a*6wKO%gw6t~g^z`-h^>nl}v6^b<&L}AWRa90MD5eUE%BrgB8k$<#+PeQhM@L&rO+!&dLGBbr^tg~98qLp-MhglF2?-qKJc5A3m>3y>0?&eA=j2AAczAeu`S{TS0%-oDJSZ+spx__j<U#>P0AAjs06aY0K$C#)_Y9zGumBncg@D2Izq<^C0Z7Nl#KZ*qhZo4d-*y-dEHJ>azuxanK)*WZP@sJdniSoEZQn>o`+M~pAcp3UL;hC)9Sji7Uus_ill|ZHUp)6?e(wPNmE?cub^iUFf3E)ne+B$s=5P1)-v#~t+<)o+uNUyo%RVd*ha7UqA%`4t$RYoK`8SQ&XJ-','hints_planes':1},{'M':25,'k_lo_num':32602995,'k_hi_num':32603163,'p_lo_num':85401692,'p_hi_num':85403035,'bsp':'c-oy-+Y!Vd2yBTy_@V!5?h+Mu!AErF=2X}K0s>|xCSuR>tYzyYCI}sv`EHG{9av$=ZA*Xv6UDi96xneM3gB)n*$_0z(vU!qv|)Atn@GHV7Szqd-B`}Rd^oDe|JN4NN6Y)?q>L$RFr`qGKAe5(h;SCVCuR^i7yJW^m7W}v7_$Q_lkm*{jJ=S3^!a%Z)}l9BW8Pvi2bc4!jyZhooRYe)fd2tfRR`Jj!kAIa4ldz$(YMVhg#sLf7l`;84^!5lNn!oOUfv#T4!0A$e78hS%tpB!21ja17cMqhMNk^<bWYh~Q!7T~mQz>yTAFx1Sn@}p`2lKgj%7P~7PIn$3x;Su7TMf$JswF=f9Mdd%I3$ouDKH0GgRZnyN)-tX)twDKQ??F6~_9Cbrh%&X=YWAGlz2CD<s`VP{K`1)sYle5XP}Ml~LPGjsB`bO~bzwh9xwWV#>DOYC?k_&16D-%F=)*wwNBcudT<ePT|1}4e|vC>e)=mgK@hOg)EKFd62@f+lE6HyE0kha(`X8{ci','hints':'c-rlh`#+QYAIC8{jhs(&m@_%%lsRq8BxG!kIh8|da%jwkZA_sghmCC%7D~jLLs4><s2q|;%Go!ORCjk$-5u`g{$A7L`_uPd@O)jL&-HkpK9A4!!}a>6a$veq-F?sdr_1iaqG6@A{FsrlQmFFXyO#R1u@kQLizG|VJ}V2;fezEjXCbfy<*JD*_Qf12C}g#&xa=kWRqxC-T)&7(I9EEqcwOb<<%o;K3%(w=Q#88*o#-viDx@?=UoS^db3Gh*BTz~AKy>e!a~@S3X5x8<nfVo!p!-iyg?{&>H7*-vH%=)MD_AA_ZyBU}TIHY8Q<%{2vvw#}fJ0g)-W56@P~y8DJ!D9wtDbLj0~NX1MFt^nSsGk9XRzeZQOmtke8+q~;A#(hucn=No{KGhX5gm<*wiLu-xK1ci4wW}cMC$AZMw_VtzvkZdlnQTvtQMt<!+a)29Nw%utMKi)tnM9wF%Y|Dr(>7b35vTtjYl+yG`MuQ<+`m4ml?ZL+r<Q%Q`2NAJO{HLpve72EO0Cbz(?j)n=Hvu>S(cy+%XqM}@j?R>|YZ?55X*d%sXjv8a!RAr^`w7mIZ$Kl+A(iUxHcEvJux#YUS@{LMnH*IjM*;(zP<-@?;Jx{f|wUO`w~!;E8OYzsYaA=f{Fo~h+qquk@YzaZT`@E)b^Ja{kc)~*{+o-$oB?O&gbpNnyKB%0gvQ|y(0@uzaR!euS^Fyt@&R4K*RjPB3Or)hgJy~e>SW1NE-Yo6MA55GUIIwHJ8fA9v;@qX<Sdg{IA5AF2=h$^lwRN>sUP8$@o)fhT<_r#;`!)B&uMWU~5BEE^|KqWR3<UgtGq;zYXhkY1Dk#M7Hv>K0uxltaS6%+LtHGTcT&X``2qc5?GC+%0Ae6%K<caJFe|Mh~rqc3zvP~yw`V1|JwrNK2!CKimoe7&8<rCB|MBUx!*4|mkvHxbd88nkMwe*;n3-;}hXojzgSpj~XT8Xok-D2)|=Y(zvtTioElnr|+O<Z}#b6_zre$eC5cB}<RtP}AImiKg50pU&v6RPV|Epf&TimoS%|S~&mKuFmkp&<Dp2jo7oxFWiO3AN*qx{MXIhmr|&#_1wxtR_pT;4k;A&{2^?21wJL|r|mzHMpNs1chE9#MIS0TC;j9Xe{!h1X7T-T(Dgr0j`2`Z#G!^S$^W>-ev7qpeFyXJ@wP+?#g2gtU0AhOH*gmdyW<+pE)B$e=1E-}d|>K!;gR`>W!Y3h=V}NB7MwfZS%!bh`uf0b&1+^bU{=|elrUBFwW|ZZvGeH_^DEat-^?r!olP<UoL4>gy`SqOpm85`ET*S&M9~hvF!}c)je}KhZxD9Bu(<YJ_RTkAKLiKVZs5gq@m8qTIJoz!MysU8<Ip+KX;fjNYD7di!3&Fv)vQC0SbbctSt6@{iYG2?=1<WWY#sf`vp(ksSEV$QaDzQJ+tt>88V7LeZj_MWqTh!V4!^*io(Tu{LVe=#3UBq#7G>=ot-$y-i=`Gd4>n$!hs3{$S?)er=xs{C7unN2-<&BH%RcqfL_I?Bv#i$r=6v1_(H;ah@?fmAQ7Ysy_jIB|x&-A<nuG|<<e19|uknI`@_V&Y9RaM{H*>$54Zp5^u?tms=mw~8N_Vf9aT>i3{ZY<!4OEd_qapJ0V~wy-?Bg4)BVy+!`_IZ4RuaDtovGA~B={}ZbczT+kd%_}&S1+d*U#i8=fRr)R-vEZLspAgcS6@4`zeS^N6*kGm>)ASeP85`qY9k(b<s&?{sqU%b%V~p`1)+a)`w)G)5qYl=MO?|nm)Gz#aD)j(X=WRJ6)OQ+C>cxJEX5h2tDlkbudja#R_*&Jz+>ErADl8+V)yu6g1Z{KB)ahP*i>Y<Y<fDuZb_#HJ^L=0iv^D*RU8{zPOhCYRS0C0DU5=!^XJ98e5u#zpmEYR^TTS_|^iEdZ3aytH?iPv=Y(MCs*q)|1rO|Hcfe|I$Y@)$|A1nU#vmxH@ScMKYV@9dPN^f$pHH=H$2CC$Twd(#Q*SF)Py1ZH~jMJPb{55t@7MQ_g*ujd*^<<v3b!-52vn581Cun>e{rhTt?}5Z7^aP>)2NhHmBdf(nq`7uC#fv_HAefJQBnA4|Jq>LJd4Fz7-M{78U`4Kq4X{AkiIS0OI1}Vq!Z)1%bG@gv3@Twv`by0d0alpdhFK4N_p~opN&W0165U^73*!Wu&F0Wp>KSDJUu_DGD+GveHr#f>VJxNwBOUP!XUApsb<_(T3{k8SXMQ12Esh%*=GxE<=4iT^${$j;@}8k%_6PnT4gLrG<sLnK@81F*efE)=*Veke3CJS5#5ggc_NeTUlG%Y+-9-Ex^Xs0p{$A^g^ROF+Rb5q5dHun2-=`7&ZhOj0wVE126#?{{S==gTVq3HZUkS920?!!bS%k3XBPi4FVJx8yJH<ggF=xg%0xz#$tTEJmF3b*1OGtI{=uN?Y41rMtBDVM#LY+CI%*jri34l!6&30B@&4wQf6jmHkm@D=H%v`$WA8{C<JN-H6w?ZOUxzFNO_qjvQCoo$pw@`>S=0mPDxH#E(1^njY(tC*fe%tRbF-8xxDjR>;FVMPdm4zYJqaAw!{X+5-5k6Q<+l%h>^pf(gBqNDx;KAN+`wT)7hu83NrIEPm)d$X&E^gR026YD~*KDA!iaZ2x$a-^07qR(PKvw;^X3C<Kp5EC*Y18!5vFZO2HF|X-S0Sj8sxu7J-~WCDDLSI7Ka`Rh(p>sxRR*Fj_C3XSdW|y}+vOZMb`Rxb;zI?S&=|bLx-Tfu*6D+0h2pC3bUlTg}|uqxt!X`GqG73r{=iZgKht8W$F)7Z+z1mzI|1=I;+R50AFZ&n(PLjZg6xXP4%l@}EsS9BY3xewFup?#2AG$?3_}g_ldylQWZ#`8?jlB#-xMd3|MOa`wsF)psvvC+8+7C$4h&kJ{g_eOQ~DoaJx6`nWbTK0P)z+BST@<>SlEm8YXmhBp@9&GPS!-MxFeskf_f{psq&_{iMY)bPDKo%OAp@xjNvT_Xb>munl(-@bX}W>Y<z!)j}6uCHNMS6t#W)Up{Y#)axSb|t-{yoOcHWRz92E7=un7OR5EU@@7DN(Pfz3GD2$62Ysiq`ZX5U{;iu(o0ztz*s4xw3=DNX45%U^|g&noQ6tZuBx)7{Zeyl8}};ja&t``n?tWJ@91i|(tV?~t@n?%wmaQCF1Mkqv9z(Ip}42Lr=82)+S__~J-oKoZr=5)&72F>MV0jYKYF{`n%Iqujuzf!PDyn+wUESZY^kOfUn;LFK9!S_#VF1xBp%06l8Fh)F^3}$g-3^n2KxEz+lzEVz~QcNIKmC->FMRY-wz!S7#I+SjSM{)el#jEITlZd#}QIV_@tDq^lSn?olGKUW~3!kGAUUCrKb>53C9V?e@Eo34E%4AvwkZpEh8h1Ov%ckP_nZ#fC?d%O3luuQnRws(~}8DsMJgnm7I=0eh3$toe3OtBsMDLU~I&J(CF~6u#muD!7q#sK>Pcl_oIFNe759`_D1jX_uB8f*Jq!{K7=RC-QH!7orSTUHbh-bO-&u51vN0Sw6=40afKrga5scI0_o=AhH^)_d%AnNq1=#gHy5~*Gt3EQZ)b03Yb$u{?HwHUIKrGA5l%>FlnWB+ibMjt6Ve^#2Df*%bFi_u1x&$2Uso5Zt*s3Od`kcns-v!?C@Tw=l9ZGLOUuY9D66TfLm&_hO)a1cs;vp!NmUuJLM0_-RdtAlhNb`w00=})SxH`2Mj9;r8?cnP*p3~dpe_FulK>8sl#-GHga22Rl-ROkAOi*i1u03uxB=4!jC{+wg#`%Q8<-d51WAy{@8~x`kI**TY_rWa+ibJVHrs5ojgXMge*r^yPpS','hints_planes':1},{'M':25,'k_lo_num':32603163,'k_hi_num':32621619,'p_lo_num':85401692,'p_hi_num':85403035,'bsp':'c-pO6VVdPA2)q*a;1Bmd&2&dW3JR0iot<yHUwlRp3MjD6OiaXn{`>u@CMqIoKR<szn16c4<6-}@^|e3i?-I{D0&|{c(e?KFc28aZ|9lhskX?=ll0KTkzR$uiGiI?R_e<t4Jwtc^U)84`X+RzWbxD?L{gXlXP=?hVTyaZxFshFp)7Tb#3${MS+4e%>Kc3%i?{zQ@Eyy-gITF#V?zPGREGZWBbhm*|1Qn#Awf@#6g7dtLyA)ye(G)EEfcM$R@+i)XMM2})jtR^OhU<Acx+d(7iYl0sbM&*x0I75wa5#V`sG>O>Vz-<EHxuG-@oG{>)7se>ohD5Lv;>}E$`QcPQueccJaOpnn5S7fZ4oQ0O_F{@0FTK?cjTX0WAqFxxpJ%Kwr8VSj;C665A^GBtXQhKAHfmYklPE*kQ_aqlsZWZCC5WfOw;O|OGL{n8t$)`1j3^=^_;=Mav(oLGI*5S<Z$PP^c(R9ebEkhOXw<L%WCWruu(}vB<T)gj13IGLl|o-<i+{$Grlk*p(oinPl+0>1jm()>@XPrI>!MB!yaWD0K$;n`Yp4KsR`{zRb`nAZ4&|wLw73K(j6@EnZX{~VzZ_d2I~@Fzh(KV3!!Ff@CFUQE6*CP0T0<{%o&kQkqTmc8OkRErqjKhNFTFyY9H0pw0lwEi`(_HZ<dmVQ%<p0lfAh)da65bdK|;jHi^Us|JHyInVQu#>thGl1T1iCm2UOGSRyDTV|0G5mKkYTaKv1i+L71naC<!qTgMo(4fi02X)h=zz{*7(A{eXeGzyT*iUlSgF!A>Fb;p0Uyf)7Aw<~v#W8S3y*O8MqCfB>6&2hrlWjLV)jMGuZ{^f!?F;Xi&PMEl-Rf1ZNz_3m|MzOA@bdMylW~MK$+nO$`_O}=E`pRv2;ZC{_)^Tw(npYPWYfOtqh-=LRGZeiE5!~Mk^g`{^V{HR5@oQkRR822_5faF#Z10ssX>n?dwH!o%L$f+Hnc^me2}A6E_4py3K(7zIR0GyG)n}dGrBE8`r)D1}<yvxwfEi@eAz1QmT|B{!NFDek_n}(NW1U00)-tE$L3k!zrtXqK6UFMO9n-mwrMW5i$|w@y9)k;XC@xcKbzNs>?G8n@4CIT}6TL90&iLklNwm{A;_V}E(e6f~eaefqPnshs>!4Wy(NJ40iRuDG-^|()>DV}HJO?luCT9AUR!;5fRFmck9z6pw_F8gJFr>NlD{rcS=5M;RDr4goYV$F7wjOGOJA>qhjB<=ELrGqnx)%a^=G{|JDgZG|c~FFi_14eBlzy&na@6SIg;nojJysdS6Yag~YX&H7+)%g>uibucz(kux39KOPY0F(nZI$WGZ5Jbz@IRrP+5#|K5CWp&gwn{f-r8h`oKn~r@n*}^zXZMBj~)?OJM|_1Q9}+XyWt)YYzgN#OzV`R@8K>4DUxal;xzzTrTd(zhrP}rKuSqRav3mv+iA#IxhYNfjT#WJ9a+6!m~=3|HF4Q>ZMlcG&+fx-B81PWowE6oE<Jk91|a~MxV;eOR#oL|=Gvl0+F}<5#dutDpmQlwX<S45+XWhvU_)p052+Vu`&PjJZeer4jjB=(mDZlkeS`se)^2%ImJ^|WN`QBo#SyQrYc~94!v{h_V22GJ6NqT$AN~N;+;J!','hints':'c-rlFXIN897p?*!fh44o4hbZXgpxw<gboox=p89i1e798Q9w{Y1r$&~5W9$qy<t~`gI!Vds7C}WDA>R*wmUoE`Ob5n=l;3BdDqOWscUA>O!i)HzEL6yU!f0QS@-$_IjzUxn*Gx^UMB@38bfRD9wv`J_;fVzQ0BwF?xXjHx>Qd3UaAN(9MH7!mi8{H)cJZh&Y8N#qdsE6t{n;IGsb)PV}r{KYEt3?oBf)jqxSvX%l8SgXc?5O?=6Y&ZS}B1+$v0MFi?u~Fx)=g6!#+}g-jeDzFKqb>Y2TD`8oCp5%~j+gLd^XcVz>M`ae4~92RyT^0U6UnKxuxDZL}V*87E;U}cs1oU`crfz2%&ZycUGyfAo2V(9(jS5Jjsh};xIbp6oLR##vfpx?tfgeqm&JJyf$I>LmVV?ANtL%JC;{Ykd$7p>*R_L=pax~aEM9a(2-K1N!4r|IMU>s4RH%=ipc8n&#Mu2PffpT5hI^fW7F&&mK7p`Y!%t-C7YlZ-!OFMOQCSY~pBea>r1=x$oxxLmhm{oC2Zf@k>)TR%LubD3+J+DR=#b<<uEpZ(0&-)`20I2PJnyZ=N-W5BOR-!qixS?v$LBKBw+urFNhxOn2=T8~XJQ83H3yyll3u@}pAHxUT_C-3h_%su2Yu{^Z^K9Pr7H2!4$r3zc|PnQf!`9z=n0fTv)`fk8St$m&qJ}+bDk|nU^8vePsY7Ntw5~`yMzuWa$`)}gq72b=~PGE=d_y2k3uqyw0(CS!YPQRu5dM=NUgv*O@^DuM?_RcG+Xj##b^8BBU<vSzl=d0VMyy11N_|bIVpkwwTLm%1eMfOD{hF^LtH&fJCU7mG*PU$EsF3#ZQc}CWR;mDW1<&Tm_U)Lx2%x=GJo%mtXZlkepFQ2|NS~?ox+<D`r)`#mW6C(N=G~Q=AKNR$Gud;7&9`HVjG;@l_u-Jli=9TqV(#RLcm!#cYv-72_%4J~%VS+0m!<tuXmz;PH+hSnzlULM3Wt{x+*)8-{?jzBu)u(pp`8a<KK{Xa0s_Qss<(%f$y{~JAFnhrf_ms@$d28-xH`!HWUz+_flqXzn)8qBmV8OW&t$HIPA#I0Af6au4bz!L}?6}9C?=#fUPS_Id-*WAu7yYn1Mayc}Bwt4b4b6YZF(@tja5CE{``+M|n=wxX_F2*k&sCS7K0r^DRn@j19@%Ttuu6dN@Bi*thx&H@+zJf5S}$s=df(?E=aDXhN0cE!oqQ)L?H1aD9j~G5ajyMj5$Bl0!4*sQJ>dO)`z4d;grg-t&mL`wSxSNP7otutGJel(ug;tpJ6}#7ls5V!ZF7BGzUA-LyDzf99S&y2H>VBj4wk8Bbx)LM?2d}(nuJPOq_w`5$qT+6cvF{meCy?#v-UCV7MnIWr4xs?S10t#PE?yX_DIa$;xDkU@ryD<^M>*Cy4p~*#Vt>dvVrEf+I^9aR@))X+{2lt22T{t|NP?d*nN~fmxj5;xW+}kgx$L$yli_o|NWBh#n=)`DQg*Txu9I>hRV$=&ey#3FgJbf`}<oz4tW-HZ0?(c&vS3=(#`!;h;b|Se}Xwty!P)Cp?g2mR<Ar(D`~xK;A3dr(-rz=iB;*-T@S2TIloWUi(3BCk+N7lp&IjjOSvN_mQ!OsmUV_XWa=Ta<ry8rL*+x~cm0;{DHparisOF`FsV7n(n0qr7p4fb4%*troH5;hECy9`G=hL?aBU3QU3sT4qt!cWLH%vPrZ%m&fw>R5FonNH*H_GWkzqD4e!=Wg!sA*8`ns+rvGobmaxGla0<}ddk}DT0cais;-cXhuqC{&j`-HWRJXwA%E<DmXwsPVA4D+@6x##1~x8B`-_YxKR&Gzhs`<Zed+jraV<n^eKE%vxY=nk{eHr81Gbs?y2Px&ckuZ`Q5jiN2B%qIhu47_Dv#``57&d=%17~a#OLVZ=BYWbVN*=DkOmHO3NURGBTP2a*QD!J0Ux7TlIe$XEO+#!2$B0Fk3<;-_|#8u@Z0?i)zSW-GR|8L5#0wQ*`CZ;PuYK72Hd!~L}z5C%Q<aT8EVl($fWF-pCzWk*am5JVYt+F-+6OVPXtMUkKyD-0xzv@-u@fjQYGzZ@5|4_ADIBTA1G%l1FryWQLq69L1G^FT2P6*!z7f6dVjy25<OthZow5g{uW&*vnNFMmt4I(Sp(mhEYk)N2mqI6yBrE?={l7B|A72C@1FyC6eE8o@renKDNuB)1|+&_den)~eJp$9j2XZO9<t2GUM)%z_-4Ynt!&uGAwKkWJ5H+3R-MwD_aEbjDz#>N5a&!;S-mBVwfN5_lD9+ma~?x@P_)bBp^CUY}xZr8?(_9q4#jI=uX2%b67>4WQQ_3y7=_lCP~Ylt279dlWt&70dc%W`+`LZoKSQ0`efkN5ubxwgw`)pG+gA4WNmPmAS8TeXa;YVAKXAiT{yVt;hye}7`clg6hVUHAEvt7qM-m$t`ZB31W)pP62>@A44xyJ^mv!A~Z^%U&U7qZX^JpJ@M{>uL9(@A3Y&))h+8wb!!8zmH#>rPCIYTKr(I)s1aGCK&mbl?L}N_V7Qck@n=`qNi(5G7h?0?GbRKrr9mKj%?&Ljh?P>^6gcUx^^xzICfyLT8Sjwu)wqJ-Gax-;i*sWc-B8{NIW<2qlj=%YPjM0!Zho%TaWKK`hfB`QESsxo$Zn%XP&eAJa>PwgEe82&ej-huPu{s=M{v-S<OwoPbvL1duim>bvDb6O0HZvOOo$c#u^yC7Je=AN!OX?_L%qSGt1i+w-@3onTtA#E;kDgc&U0d{=#ice2*+Y%_v{H@BNpONQ0Taf%Es)pQwJY{qtWT&yp^q$Bg3IxUowst{rgwxbv=_uF=xatF$GgCP{psSZ{gm*y=peIaTjk+nMyX+@o2KYTj-5(IWPA(>CraMcl+RHpsTSMg4w1<bJ%!Z{4~Vzt(+T@o?T|x3<<U4!J@v>iz4(^M!4fa5GM2-^37#jP|}+#ZNz7>dspeSQJ*E{&Z%R$en_vx<1~y(ER(_I>Qo}(5>6pZxE@wdF{~sewb3+_gGBKy=TFjr4O%O8(W~9S=o8`ci`ErmrrT$hoz5wf*<W#R{rMB`|7lCobizzo8oiOXyw>*x6V4Q9==DG8?^miSCx}xc-?Th$G+NGPgId@dQMu2DZV*b2>B`{$1^{E{Hz{+SAC^41L5!Z>&)8d8h5+h5}DC$&X)qs)3E$4EoHK|-tQeoC_|whu#9bQuPWIzN=t5a1kF0wuUpo2+cU<x_m@1`T)r!bcP0APNHgy54ewZ$1CKkRv~Lg`dS5^HbK87(jq)7i+rq0Ml(ZX$%WrQ=p4htb_}<LXcMk-9E&ZomkoMIr?1#6R8<{sWo8d}o8<l@BuN{oA#S?iUhJ~DssJFP?u=?@&H*uYL{8e`+$f*n7`Hxht6a-%LrrA8&Pm!LQu`_Q?%1sLo`}X;-i#jfDw8|UwU!q4*J`iW~^O~E*4#HjhXZiKNu8P@Jo25zQiE|&eSE&2%o`p>4mppJw`2AhGE#q{&H?Oz+B5C4I^9W*n)EC&sPNi=%U<bZ6tU1WJox!>E<k;#jNv_R3?plBUlNWFJE-C7K&CD~Nk)&tk!K+TG><zG~2<NkXR{4FUbL6d!n`V!MeWcP)FU;A54&6}Kn0{jG?BSQ>4PGIk?N&+>Tca(X448g*WBoniw@6`E(l}pF@??i9wKzNOE#p}|LKQdcUmvaC@3j5d3Uj^4)~2TNS(W;WgJ=hnFC-5nQt$k_n6huYrLs$H7%O||Z+~d{Xwc7zY*)#y#GW;NV@t-G-W_{4|IzEOqm1Ws2K^G4={|JtBNca)PpVs`l&M81`2-w%kdou?@{x(Vxbo-lr3U59il@%w)oYBRquIIq<E>9a14^I2Nqn*2<!#3M_8p&9-}dF)^SQij9pPE}u=9mz`wP2k2Z-zH&+K>^sWkXB_WSMF_SvPvtItoWwU1qFZr#18uH@nB8>_oZP74|jPptfCQDMI#q`IQ+VnhFi!M}H&U)!M*u$vjZ!lPutSMP_JZ4QrQ6AN}3C#^c<mwHM2{9l=?M$Wg0rJIg6jeXfs^m1jK?9GWRlZhYg72b}Vj?Rw*%vM!OQ$x~Cn)8}375tz6dCl^J>)mW9qhA-_x-Q6w6Z@r4)IJ*Z&aqJ5%PlB77#z}{)!+Yab=Z!X7e8t080}A}Lc({?BeOpuPF?wReK)ph%cVYZ$6oh_A`>O!Uj1V_#d97!N{b0wAD1;Rowc{_?Ak$({w5S*G4lS%y{`0++c(}|UY5RmdyCqUg`yUc7E`4`<FM0xkDk8zh7si}!<;FJcNQ$2-JQ;J+H!2yx89o77HW>Qn^NFKbC?Y$b_XjR6JtDTGEdE(sk#k+Ho9<ajVnuRoJ5FQ8^nJ+`lgc@PCq8FNNI8JST>`7;%isl&0f7|a&^$fm-eMsBs1@(TXlVSarAZEm5HIgMIOTaTup>JYNa_r<6bfR$<MAA64HU8E1}`a9qD(sU-h{1{ZMj=ERP2-WGbychdY(*5zI(yUv|-Xm|wr+?xmO5KEKD?ZY)Ba=tF;9;`;ijkyYf)dXD!GzhCguJu~jq(|+RI{&_6gv{OtQtQ9?<f%S&ZMLt6<EDqEZchj$y6}6|)ad9J6$C}-59q8V%Ao6^6w|Nhy>x9?$4x6-!eASYXv0Fz@UGDmDrvK2TruMR`t@S;R2)p{;vkqP>7^&N3FI8<E4d#Y490@#7&9ka_n;lKD(OPjn{OAv4N>5mQV(mNHiZkg|pZblzAzGyyjMfzf^im8w3*lX5U&r^Mxw%!Ov|~CW71y3-ZFYGC7jfzi$L)TioYZp1s>mPhl}nV_pcnj#GAXZS8#eZOHaX)QHxQ)RB^%SOabBSJTgr?%c8#GI#>kA9n)k^cQrBqh?pXZ!e6*Q-qwyQj+oOTYT>VGIX9b<OW+E+l&F=%Z*B!ZT8~Mqz{!{<&ABNHKnOE9QU+*2>J9~cV$g2KOPoZsolV#hs{V#J<G%Z}l1OvP+jUTlohrV4)N^1V4Cii{c=>WfPMN|t!R{t8HhuyQr-=cQn&Ki%v?{Dt;D?qP2EM%6g!N>l*Z?DHU{}u0Z@X-16S?}DRzdMtw>X2WvlZH7ulzXsq)o5(EPxNJ6tE|d6f2h2-m>7k0xqh%EaSu<eM%^WC*!izA<jULe0~<8X(tZgKM!~&T^$yu|-@9>Y<kKgd)uYqJEAwwVeyLH5M|{$B?moNAspTW-;s;@v^PbP09PVfv_gFGo{wiSOjOAyuhK}s-*p|^z{Je>F!DR_)yXtcHwv9h@tv@tTBC_{#jdBv-?NIV^x<rIuACI1>gp)R;Wk3CbI3RrB?v=9Q1oIYU|JtVQ+X5x|^Y9pP1bvHk?E&`O%$2t;9;s{!tE#SbEHe(e8;uKo^?2{xioh+a!WJQBG=7g;XgFfgM%=gY$?PTZOAHpPl)Q*Vp1^k<nBTX@;?C^*$x9OSum0Y7tDs@Ak6?GQgZ<Z#yT5s#s(jmA<%^FGb%va-+v+<zy`VcTD~xE^{Be)Q%7fJh1A@}`@LK%6zgIra8!ok7t&?_iM*W8kDkqbAP4dru`^WWW)1KS!F*Db8Jyg5?USGYv<#XJ9tLGc<<=OV=9BIj_X->>lN3h{D?(Q8}dEj2__};A7smK4`+o&@iaZKxAVAMBdezQuF2Jgu~w|0b$*~~n*XRckH$t=RJ)hP+-t9QL26_?omj7{D=ek-`YxbE3M4-X8!8SrQ<I6#@x_j<7dDwi_WzOu8XlYOc(^H^c)%Gb@$$gA$S9KV0OI_Qk*k;2Zo8}M)LI*rn=UjF>;##6MG>VtD{|B4A{8LT>^dex>2^`?w8th}y6zw?~lV9k?aJ@P)MH5*E3B^m<`4^-_`xHGQ2^1KcU*83uO=!Pb#b=zKP+z)Hlcs}-M#!LVuB@kySLjfd{3h4g}P_43xvJy-MrmCW<3WKSDk}3d9Whw<4t_npc1+6Nei?R|_m;@N97zk4VP*PD*R%E82tO%e7WES)U8PHc@YpN0sha*4<s3}|U|Cyay3v4p43Y!#=RfZ{25CD{*_~&sHPXn6akY!*Cm{n0mKvTe>6s`gTi2~4rsi-J&z$koj0nh`&z(|B*O{(e$BuWh$hQ^>!SPd)|jYMLxI4lN*MdPqI92Sd0qR>b+btD3^0v4-+Q`AENi@~5UC=C?Q7!3dv8l`~-_E0EwB(RA_DS$*GCsQO+4Xy@Phr@wMMG=icYbbK+2z3M;BybHduLcf-)_`hpcnpDn)c^^OfCrOlK;zWa;UK80ObTAH3Jr_~SSSW8S{<bhX$%$%R-=woSA%B6V!*nPXi!9f2T?<)A{3{is-lK~1nkAsX-yst9J&)QnBrKVQ~xhO9n=nkY^cFus%l_c(CSzmihw3!P-+MQ5vz$u6A45D1_^eKNFd<BK57u~-~li=EDEir2J+CNK?`03qmIQQp&XG260p}ev>JH0$y=aFAW?t;2AN4Cv2?UJEG|z+n@ORQh?)c(um*(BXY&p8SvrPXz8+tX&C#N==sXUW!_#N$a@cGg9VSzYr9~!CX(S>ZgU9HwSS%2=K`o03psmdyGpL#jnkIum0=tbtA`vJA3XNd0w6$3}pqW9^BD0t}peLK92Mr_xbD*O>SC_}<Fj-)F14AxLhe2YH3=Mb&20Rv+k<aJyd0dcVkm#CFcOFll$6;!7b@iEAU^Xg|t;M912n;HnLV^|s>S#nVfdqC5k3*vo8XAg#273&LY2u+h1J8`ZgH6I{sG-%Ms|T)$I$9k%eCXIwNJS3Z5DXfeH_*^fI1KTx{HdSn^`8_AZY>s=L*nsJO2mOR;m}All1w4e$yzK537Q(C!`0#&GL4M5It*jJ&_GXUXu@ZT#fBo0F-w<B1quXxEuJ>W81tD1IyA5;Vu4s_$T8%aicCbNA|sx$fJxS+fW5|otAf)&Y9KL4Gm(W@Xw0{=F*h^j3-~UUu3k2#W<mpRnWNm#+10{YWT;Egr*f%0x}V&`Q!e$D+L+ooiVbB_nbZe}gSnHrv$>0f*idW;m0c`cEdJ=pI+>S?g}cm4=H=!BRqz==wD?*i90^Cp$vkBq&Jvlsy^ou%*wDmemWz$l+1kU=(!)Y57KwP;Jf^F;lbOAVt%+D<Ew&O_h|GmTV=j}+G!>egh>eWIA|rjKK2u<9V9eKJ>aoap3Z6>E)A3YIydjUz<*?W+zCO5?K<fhG>P@D9v_1#Y`kYBk)5OyifdK^q2-?~NZ6@JQ`~O@2N%i$6=U_4k{|Qh6egOmw28mI;x{y#Guqqushz4A?juBVH<LKz=2u%!41m;3RV|`tHUFgmerxI<25Us?vrb4lug`=g&#M#Ql(^_OCHsb2?b$z@gwlXI_XMdMKcY70KGeL+)gjbw2ah4?6Cq<Uxn<`KBOY?VfGZ$D0EQFTAH2--4^8)7wO6Ld94^9us2$gzghGm9lMPx<Fd}Irv7DQ*qWXH+<`~xh7RzfS0wL-Gva^iu^36x2ECB9C%bATk|Cdi%SU}`_-yaY&c6Z~BKUH#pmmH^M(gdC7si)_R;Vp||~keKid*@i~O0(L=SpjTc(pfo2TXjb-|VDBst)8m7E=EVj3q{Rix>`m-V9Dq2QN`N?-ro;xz=EelelB0utlcIus6QhFV36a6_IUvSI1k0UGUCf-V&E0IwrL!#JKm~|?vEjjfF(A$cF&f0E@Tjn0zhFOa9}6Fuh0NDdF1L&di&WG_PHKOJ_Wz&u1F-UT@OHEk8tX&C7I1|MVgK7TJTg4Q9~cJ`4RWCYK8`+));<y+iFI^DOhjB{Xh2xNoan^Z@WAjus2UQx)cE9-#E78C;Iy>)a}u+%^Rm;D=0*p{2LIb5cV2$xq6Ley(^BUZ<`(CdE?izPFEJ~rqN=E-t~4h(e{TKyicRa+lvfm_E}54Q5*rs1A0IL&Aw(weakLY0#XLyZ9BndmjV3QtbIpd@Rh2EZEwxoug&D;QTIxWqdP8k9C@;+}$ys09P*YV^U(-}oS&~zd+puocs<m}1DoS!oauXAil0t%$k`fbx0=yli4z{&56%}h%uPMn{nq6I8Syi=S>4K#hRh1Q$Q(;9>TH)Nnq$LS+;^Sh2W=BQKJ?&lXZ7M65Evu@6Vrgl0bxBD<e12TcyqN0Mt5+{CuC7{HQII<~Dn2~ICu~-*ztq{z#ky=+Nl|)XUP63SW=sOuYd;Sk7m1@)TvULUQ+TkCyTrlX(qHQ0=;PsHXJKa{b#Vf37gvd+i-VnojfDw+QaEfV6$4?jo$V!d5<5p*YjZ1eiJgP3mAR#vgN?n7rJ1Ffy^Vt{q!ru86>~Xau1McR5Bw?_WFq*!kcf`<4i2_<juJb2iL-;m$_!YsvbHuimpD309PAwJU7TE<CH4{rcUMn$si(}#+1bfe;^t&+VQXP-4z1A6!pu}C)Dwc=Kbxz|l*xVkL**gzFn^hEWI%MV+|R?=)7i^e>Jl506zcDvlpL0l5*84Uni>WI&?%uQ$)SGWbvp}))Y;y`-W-UTiP+xM&eYCCXgnt_E==wn9U0{79Tws*lZMD;K3>40r-zfo-#5U=+uu(n_m$1^mb$w+I=H$xfLE-*z|_cu%hl7;V^B#{5|K(FLa!{vYYR%SK#)FCZ!a%Tsi&8xhlh)^g_EPHmxrgjyPK!GhnuUjt%cCc*hG)d_Hc1`me{ySz<HPmTpUa+1xDb_M`zMZg<NAj4j;VZs0=UxnW)EPYtbom9fmfYN+uIY1TC5tl}@FQ2$}>Mg-j)Df(#ZlDZs@6E*IiI-&lkqP{|ZUKMILLnoKDaGE}2Upn^6kl}4vPT|f;{6Sz1uDxF5BF~Br5ik7yPt}aKLNvCQ7r-cOkA~IMOLE&hEk0totYp8Q{_1HY{O=an_*-QZ+ysS+HmO_E8*xp27#9`^_@N^AywY2HlEV_fKqnXH9;^1IzE)qD{IDk*ASRk>p5D5&8IK~2f8!Iz&GZT?OBrr2E6^jHyfsuicfu0`tkb#uR0PYG?3nV7s^DP9eVlnsx3PnOiI|usQaZJRfpiL|^HwC7|Lb1SzXQanA<nY-#U?_v3&0x~aEzB*gOijhcB10=HGfN8-A?O2r6`AIyLQ^9?TTjF{(&Ol81HVg~uBAmI6BGjc5i*{H)5H<67`~n^hsD$e&KUTtX)~d&z`fIA04ItL0)<Z3gvv}NgU+C9gMDPs7&L{Z(`YoRCXqq_mI!z>7L5izx*BlifB|hSXecxiTn8ovTr?sUuT3XYi3CmHWuYMl91Rfw;Ee$v8giKb95(R9)zlCmsw1X6Y1pJFN&pBoI4A;t8FW-v3`GK`9F0b6ps^YdCjfmwJzy>{#W)o#9s`^&G69RDP>3XOSIEHOqtYl8uzm`afFlC0Oat6H;3?Cnpbp#{26#42ye1ypQ&6D|ZYvmyC*tW~7@0&RgXf04Zwk0envkcB2hKVUhX&3h@bmy9fkaIcIP4HW^Q5N^o*M#DQ3WM94ICOp)YK#ri6jyU{17ObBocAbb;sirO98tKs=$wi4%RePA^{VS>xhNu71&0_Z0aBZM@9w*MkG+d+`v2z4M+lTIu#zO1|UX&>45!JkR1hG0wo1!f=CVEG=O~o)&g-wIK*6#P#0i!if;iX1!-tP5Y^ErU`0(89Gof&g+L<V5b1#{2<;^GR92Z{nt!0+v??$~qk=pFzN0$HcA=w%!_^c}5KC~j&`~46YLSXVhASu(7z<8YeUh_5)ss2MS62{D&<P0*MZgvJL_w<*G#H`auMi!d(h6b*v1kZzX#W)VNwGf=<%RZRlHDq(E?DN|-c6=cfG(+`o1y>|G>wAeLDx@3^$&rc<n+q_q4!Gv;ra?Pt~ANkm6a#85>&4Q{bit}VCgfb@ISt;pzl*V3;HOC{gesF8cgMX22~VV(Q9g$lJXxz%2Vp!4l4hy^FOwyN(!ws)eq|VuOYCs8Pk}?G^R0)X-s1p)0oCIrZJ6aOk*0;n8q}wF^y?VV;a+##x$lejcH6{8q=7@|2O^*MWYa(','hints_planes':1}]
def decode_slab_payload(rec):
 M=int(rec["M"])
 if M<=0 or M>52:
  raise RuntimeError("bad slab M")
 scale=1<<M
 k_lo=Fraction(int(rec["k_lo_num"]),scale)
 k_hi=Fraction(int(rec["k_hi_num"]),scale)
 p_lo=Fraction(int(rec["p_lo_num"]),scale)
 p_hi=Fraction(int(rec["p_hi_num"]),scale)
 check(k_lo<k_hi and p_lo<p_hi,"slab root bounds")
 klo_f,khi_f=float(k_lo),float(k_hi)
 plo_f,phi_f=float(p_lo),float(p_hi)
 check(Fraction(klo_f)==k_lo and Fraction(khi_f)==k_hi and Fraction(plo_f)==p_lo and Fraction(phi_f)==p_hi,"slab root dyadic exact")
 s=zlib.decompress(base64.b85decode(rec["bsp"].encode("ascii"))).decode("ascii")
 leaves=[]
 pos=0
 def parse(a,b,c,d):
  nonlocal pos
  if pos>=len(s):
   raise RuntimeError("truncated BSP string")
  ch=s[pos]
  pos+=1
  if ch=="0":
   if not(a<b and c<d):
    raise RuntimeError("degenerate BSP leaf")
   for v in(a,b,c,d):
    if Fraction(float(v))!=v:
     raise RuntimeError("non-dyadic BSP leaf coordinate")
   leaves.append((float(a),float(b),float(c),float(d)))
   return(b-a)*(d-c)
  if ch=="K":
   mid=Fraction(0.5*(float(a)+float(b)))
   if not(a<mid<b):
    raise RuntimeError("K split dead")
   a1=parse(a,mid,c,d)
   a2=parse(mid,b,c,d)
   if a1+a2!=(b-a)*(d-c):
    raise RuntimeError("K split exact area")
   return a1+a2
  if ch=="P":
   mid=Fraction(0.5*(float(c)+float(d)))
   if not(c<mid<d):
    raise RuntimeError("P split dead")
   a1=parse(a,b,c,mid)
   a2=parse(a,b,mid,d)
   if a1+a2!=(b-a)*(d-c):
    raise RuntimeError("P split exact area")
   return a1+a2
  raise RuntimeError("bad BSP token")
 total=parse(k_lo,k_hi,p_lo,p_hi)
 if pos!=len(s):
  raise RuntimeError("trailing BSP string data")
 root_area=(k_hi-k_lo)*(p_hi-p_lo)
 if total!=root_area:
  raise RuntimeError("BSP root area mismatch")
 if not leaves:
  raise RuntimeError("BSP has no leaves")
 for a,b,c,d in leaves:
  if not(k_lo<=Fraction(a)<Fraction(b)<=k_hi and p_lo<=Fraction(c)<Fraction(d)<=p_hi):
   raise RuntimeError("BSP leaf outside root")
 raw_h=zlib.decompress(base64.b85decode(rec["hints"].encode("ascii")))
 n=len(leaves)
 if len(raw_h)!=4*n:
  raise RuntimeError("hint byte length mismatch")
 if rec.get("hints_planes"):
  arr=np.frombuffer(raw_h,dtype=np.uint8).reshape(4,n).T.copy()
  hints=np.frombuffer(arr.tobytes(),dtype="<u4").astype(np.int64)
 else:
  hints=np.frombuffer(raw_h,dtype="<u4").astype(np.int64)
 if len(hints)!=n or bool(np.any(hints<=0)):
  raise RuntimeError("invalid kill-step hints")
 return(k_lo,k_hi,p_lo,p_hi,klo_f,khi_f,plo_f,phi_f,leaves,hints,total)
def prepare_submission():
 if not SLAB_PAYLOAD:
  raise RuntimeError("no slabs embedded")
 recs=[decode_slab_payload(r)for r in SLAB_PAYLOAD]
 recs.sort(key=lambda x:x[0])
 p_lo0,p_hi0=recs[0][2],recs[0][3]
 for i,r in enumerate(recs):
  check(r[2]==p_lo0 and r[3]==p_hi0,"shared p bounds")
  if i:
   check(recs[i-1][1]==r[0],"slab K contiguity")
 K_START=recs[0][0]
 K_MID=recs[-1][1]
 CHECK_K_END=Fraction(63,64)
 check(K_MID==K_MID_EXPECT,"K_mid exact dyadic")
 K_TARGET=Fraction(K_TARGET_STR)
 check(K_START<=K_TARGET<=K_MID,"slabs cover target")
 check(K_MID<CHECK_K_END,"K_mid < 63/64")
 core_lo=p_lo0
 core_hi=p_hi0
 pt_in_lo=Fraction(PT_IN_LO)
 pt_in_hi=Fraction(PT_IN_HI)
 check(pt_in_lo<core_lo<core_hi<pt_in_hi,"p region nesting")
 k_start_f,k_mid_f,k_end_f=float(K_START),float(K_MID),float(CHECK_K_END)
 check(Fraction(k_start_f)==K_START and Fraction(k_mid_f)==K_MID and Fraction(k_end_f)==CHECK_K_END,"K boundary binary64 exact")
 k_ref_r=Fraction(K_REF)
 c_rat=Fraction(C_SHEAR_NUM,C_SHEAR_DEN)
 check(Fraction(C_SHEAR)==c_rat,"shear exact dyadic")
 check(PI_HI_RAT>PI_LO_RAT>3,"pi bracket")
 pt_min_rat=-c_rat*(CHECK_K_END-k_ref_r)
 pt_min_f=float(np.nextafter(float(pt_min_rat),-np.inf))
 pt_min_fr=Fraction(pt_min_f)
 check(pt_min_fr<=pt_min_rat,"pt_min encloses p=0")
 pt_max_rat=PI_HI_RAT-c_rat*(K_START-k_ref_r)
 pt_max_f=float(np.nextafter(float(pt_max_rat),np.inf))
 pt_max_fr=Fraction(pt_max_f)
 check(pt_max_fr>=pt_max_rat,"pt_max encloses p=pi")
 check(pt_min_fr<pt_in_lo and pt_in_hi<pt_max_fr,"outer p order")
 check(pt_min_fr+c_rat*(K_START-k_ref_r)<=0,"shear p=0 coverage")
 check(pt_max_fr+c_rat*(CHECK_K_END-k_ref_r)>=PI_HI_RAT,"shear p=pi coverage")
 area_s3=sum((r[10]for r in recs),Fraction(0))
 check(area_s3==(K_MID-K_START)*(core_hi-core_lo),"Stage-3 exact area")
 area_tm1=(CHECK_K_END-K_START)*((pt_in_lo-pt_min_fr)+(pt_max_fr-pt_in_hi))
 check(area_tm1>0,"Stage-1 area positive")
 pt_in_lo_f,pt_in_hi_f=float(PT_IN_LO),float(PT_IN_HI)
 core_lo_f,core_hi_f=float(core_lo),float(core_hi)
 hi_splits=[(k_mid_f,0.9725,3,5e-8,24,14),(0.9725,0.9730,2,2e-7,20,12),(0.9730,0.9740,2,1e-6,16,12),(0.9740,0.9760,1,5e-6,16,10),(0.9760,0.9800,1,3e-5,16,10),(0.9800,k_end_f,1,1e-4,32,10),]
 check(Fraction(hi_splits[0][0])==K_MID and Fraction(hi_splits[-1][1])==CHECK_K_END,"TM2-hiK endpoints")
 h_kl,h_kh,h_pl,h_ph=[],[],[],[]
 for i,(ka,kb,nk,mhw,cn,bps)in enumerate(hi_splits):
  check(Fraction(ka)<Fraction(kb),"TM2-hiK band order")
  if i:
   check(Fraction(hi_splits[i-1][1])==Fraction(ka),"TM2-hiK K contiguity")
  ke=np.linspace(ka,kb,nk+1)
  ke[0],ke[-1]=ka,kb
  check(bool(np.all(ke[1:]>ke[:-1]))and Fraction(float(ke[0]))==Fraction(ka)and Fraction(float(ke[-1]))==Fraction(kb),"TM2-hiK K edges")
  pe=build_graded_p_edges(pt_in_lo_f,pt_in_hi_f,PT_C+1e-7,mhw,cn,ratio=3.0,bins_per_shell=bps)
  check(bool(np.all(pe[1:]>pe[:-1]))and Fraction(float(pe[0]))==pt_in_lo and Fraction(float(pe[-1]))==pt_in_hi,"TM2-hiK p edges")
  m=len(pe)-1
  h_kl.append(np.repeat(ke[:-1],m))
  h_kh.append(np.repeat(ke[1:],m))
  h_pl.append(np.tile(pe[:-1],nk))
  h_ph.append(np.tile(pe[1:],nk))
 hi_kl,hi_kh,hi_pl,hi_ph=(np.concatenate(h_kl),np.concatenate(h_kh),np.concatenate(h_pl),np.concatenate(h_ph))
 area_hi=exact_rect_area(hi_kl,hi_kh,hi_pl,hi_ph)
 check(area_hi==(CHECK_K_END-K_MID)*(pt_in_hi-pt_in_lo),"TM2-hiK exact area")
 pe_l=build_one_sided_edges(pt_in_lo_f,core_lo_f,core_lo_f,2e-5,ratio=3.0,bins_per_shell=14)
 pe_r=build_one_sided_edges(core_hi_f,pt_in_hi_f,core_hi_f,2e-5,ratio=3.0,bins_per_shell=14)
 check(bool(np.all(pe_l[1:]>pe_l[:-1]))and Fraction(float(pe_l[0]))==pt_in_lo and Fraction(float(pe_l[-1]))==core_lo,"shoulder-left p edges")
 check(bool(np.all(pe_r[1:]>pe_r[:-1]))and Fraction(float(pe_r[0]))==core_hi and Fraction(float(pe_r[-1]))==pt_in_hi,"shoulder-right p edges")
 sh_bands=[(k_start_f,0.9718),(0.9718,k_mid_f)]
 check(Fraction(sh_bands[0][0])==K_START and Fraction(sh_bands[-1][1])==K_MID and Fraction(sh_bands[0][1])==Fraction(sh_bands[1][0])and K_START<Fraction(sh_bands[0][1])<K_MID,"shoulder K bands")
 sh_kl,sh_kh,sh_pl,sh_ph=[],[],[],[]
 for ka,kb in sh_bands:
  for pe in(pe_l,pe_r):
   m=len(pe)-1
   sh_kl.append(np.full(m,ka))
   sh_kh.append(np.full(m,kb))
   sh_pl.append(pe[:-1])
   sh_ph.append(pe[1:])
 sh_kl,sh_kh,sh_pl,sh_ph=(np.concatenate(sh_kl),np.concatenate(sh_kh),np.concatenate(sh_pl),np.concatenate(sh_ph))
 area_sh=exact_rect_area(sh_kl,sh_kh,sh_pl,sh_ph)
 check(area_sh==(K_MID-K_START)*((core_lo-pt_in_lo)+(pt_in_hi-core_hi)),"TM2-shoulders exact area")
 area_total=area_tm1+area_hi+area_sh+area_s3
 area_expected=(CHECK_K_END-K_START)*(pt_max_fr-pt_min_fr)
 check(area_total==area_expected,"exact total area conservation")
 check(K_START<=K_TARGET and CHECK_K_END==Fraction(63,64),"target coverage")
 leaf_kl,leaf_kh,leaf_pl,leaf_ph,hints=[],[],[],[],[]
 for r in recs:
  for a,b,c,d in r[8]:
   leaf_kl.append(a)
   leaf_kh.append(b)
   leaf_pl.append(c)
   leaf_ph.append(d)
  hints.append(r[9])
 hints=np.concatenate(hints).astype(np.int64)
 return{"K_START":K_START,"K_MID":K_MID,"K_TARGET":K_TARGET,"pt_min_fr":pt_min_fr,"pt_max_fr":pt_max_fr,"k_start_f":k_start_f,"k_end_f":k_end_f,"k_ref":K_REF,"pt_in_lo_f":pt_in_lo_f,"pt_in_hi_f":pt_in_hi_f,"pt_min_f":pt_min_f,"pt_max_f":pt_max_f,"hi":(hi_kl,hi_kh,hi_pl,hi_ph),"sh":(sh_kl,sh_kh,sh_pl,sh_ph),"kl":np.asarray(leaf_kl,dtype=np.float64),"kh":np.asarray(leaf_kh,dtype=np.float64),"pl":np.asarray(leaf_pl,dtype=np.float64),"ph":np.asarray(leaf_ph,dtype=np.float64),"hints":hints,"leaf_count":len(leaf_kl),"area_total":area_total,"areas":(area_tm1,area_hi,area_sh,area_s3),}
def run_stage3(parts,t_all):
 kl,kh,pl,ph,ks=parts["kl"],parts["kh"],parts["pl"],parts["ph"],parts["hints"]
 order=np.argsort(ks,kind="mergesort")
 kl,kh,pl,ph,ks=kl[order],kh[order],pl[order],ph[order],ks[order]
 total=len(kl)
 n_batches=(total+BATCH_SIZE-1)//BATCH_SIZE
 for bi in range(n_batches):
  a=bi*BATCH_SIZE
  b=min(a+BATCH_SIZE,total)
  max_iter_b=int(ks[b-1])+16
  out={}
  certify_dd0_tm5_pf2_mega(kl[a:b],kh[a:b],pl[a:b],ph[a:b],K_REF,max_iter=max_iter_b,batch_size=0,scalar_threshold=SCALAR_THRESHOLD,probe_only=True,probe_out=out,)
  if len(out["undec"])!=0:
   raise RuntimeError(f"Stage-3 replay undecided boxes: {len(out['undec'])}")
  got=out["kill_step"]
  if bool(np.any(got<=0)):
   raise RuntimeError("Stage-3 replay nonpositive kill_step")
  if not np.array_equal(got,ks[a:b]):
   raise RuntimeError("Stage-3 replay kill_step mismatch")
  print(f"Stage-3 replay batch {bi+1}/{n_batches}: leaves=[{a},{b}) "f"max_iter={max_iter_b} elapsed={time.time()-t_all:.2f}s",file=sys.stderr,flush=True)
 return total
def main(argv=None):
 args=sys.argv[1:]if argv is None else list(argv)
 verify_only=False
 for a in args:
  if a=="--verify-partition-only":
   verify_only=True
  elif a in("-h","--help"):
   print("usage: run.py [--verify-partition-only]",file=sys.stderr)
   return
  else:
   raise RuntimeError(f"unknown argument: {a}")
 t_all=time.time()
 verify_trig_startup()
 parts=prepare_submission()
 print(f"partition verification OK: slabs={len(SLAB_PAYLOAD)} leaves={parts['leaf_count']} "f"K=[{parts['K_START']},{parts['K_MID']}] target={K_TARGET_STR} "f"area_ok=True shear_ok=True trig_ok=True",file=sys.stderr,flush=True)
 if verify_only:
  return
 total_boxes=0
 total_boxes+=certify_tm1_region(parts["k_start_f"],parts["k_end_f"],parts["pt_min_f"],parts["pt_in_lo_f"],K_REF,init_k=4,init_p=1024,max_iter=500)
 total_boxes+=certify_tm1_region(parts["k_start_f"],parts["k_end_f"],parts["pt_in_hi_f"],parts["pt_max_f"],K_REF,init_k=4,init_p=512,max_iter=500)
 hi_kl,hi_kh,hi_pl,hi_ph=parts["hi"]
 total_boxes+=certify_f64_tm2_bfs(hi_kl,hi_kh,hi_pl,hi_ph,K_REF,max_iter=2500,label="TM2-hiK")
 sh_kl,sh_kh,sh_pl,sh_ph=parts["sh"]
 total_boxes+=certify_f64_tm2_bfs(sh_kl,sh_kh,sh_pl,sh_ph,K_REF,max_iter=2500,label="TM2-shoulders")
 total_boxes+=run_stage3(parts,t_all)
 print(f"TOTAL CERTIFIED boxes={total_boxes} leaves={parts['leaf_count']} "f"elapsed={time.time()-t_all:.2f}s",file=sys.stderr,flush=True)
 print(json.dumps({"interval":[K_LOWER_STR,K_TARGET_STR]}))
if __name__=="__main__":
 main()
