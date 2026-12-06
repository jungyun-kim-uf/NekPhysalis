#!/usr/bin/env python3
"""Native HN3 extraction isolation study, A03 stationary sphere.
No core changes, no Lamb changes, no cage changes. Python stdlib only.
"""
import argparse, hashlib, json, shutil, subprocess, tarfile, csv, math, re
from pathlib import Path
SRC=Path("STAGE1_FULL_RUNS/A03_CONSISTENT")
ROOT=Path("NATIVE_EXTRACTION_FULL_RUNS")
CASES=[("N11_NATIVE_V_LEGACY_P",True,False),("N12_LEGACY_V_NATIVE_P",False,True),("N13_NATIVE_V_NATIVE_P",True,True)]
HASHES={'set.usr': '3a569dd3f5bbd88b741c0d7b8d369ec4aa45a7ed0cd9b472ca9da37fb860385d', 'set.par': 'baadc83c0821444e55ed4e47201ba3396be4f6d0ed47ef8d39effd101b6193f2', 'SIZE': '3cde0d681f9f6b7ac926fd3feba048cd8ed4293e482928c4cd602351bd767e29', 'ACTIVE_CORE_BK/core/navier1.f': '2f662c6e61649ae274748b5895416e9db91e1da93c0f1bea9f199393d653d401', 'ACTIVE_CORE_BK/core/induct.f': '3dace10cb6d0def73083dc29dfd5376e7359a606b727b031110822612a17c273', 'ACTIVE_CORE_BK/core/bdry.f': '83cbf6339be2d251f12bf5074dd9bd3387a54bb5a0f89c6b943c1d18f2efc729', 'ACTIVE_CORE_BK/core/planx.f': '597ad11e679807933cf7b399987467f69e645bddbd1e048634a8a71bb4f9e677'}
FORTRAN='\n      subroutine es_setup\nc     The exact polynomial proof applies only to the verified affine\nc     two-element patch [-a,0]x[0,a] and [0,a]x[0,a].\nc     Refuse different geometry rather than silently missing the wall.\n      include \'SIZE\'\n      include \'TOTAL\'\n      real phys_xp,phys_yp,phys_zp,phys_up,phys_vp,phys_wp\n      real phys_ox,phys_oy,phys_oz,phys_a,phys_rhop\n      common /physalis_particle/ phys_xp,phys_yp,phys_zp,\n     $ phys_up,phys_vp,phys_wp,phys_ox,phys_oy,phys_oz,\n     $ phys_a,phys_rhop\n      integer es_cut(lelv),es_e,es_i,es_j,es_l,es_h,es_bad\n      common /es_geom_i/ es_cut\n      real es_mark(lx1,ly1,lz1,lelv)\n      common /es_geom_r/ es_mark\n      real es_left,es_right,es_low,es_high,es_x,es_y\n      real es_tol,es_err,es_gerr\n      logical es_done\n      save es_done\n      data es_done /.false./\n      es_tol=1.0d-8\n      if (ldim.ne.2.or..not.ifaxis.or.ifsplit.or.\n     $    lx2.ne.lx1-2.or.lx1.ne.7) then\n         if (nid.eq.0) write(6,*) \'ES FATAL wrong formulation\'\n         call exitt\n      endif\n      if (abs(phys_a-0.005d0).gt.1.0d-12.or.\n     $    abs(phys_xp)+abs(phys_yp)+abs(phys_zp).gt.1.0d-12.or.\n     $    abs(phys_up)+abs(phys_vp)+abs(phys_wp)+\n     $    abs(phys_ox)+abs(phys_oy)+abs(phys_oz).gt.1.0d-12) then\n         if (nid.eq.0) write(6,*) \'ES FATAL fixed sphere only\'\n         call exitt\n      endif\n      if (es_done) return\n      call izero(es_cut,lelv)\n      call rzero(es_mark,lx1*ly1*lz1*nelv)\n      es_l=0\n      es_h=0\n      es_bad=0\n      es_err=0.0d0\n      do es_e=1,nelv\n         es_left=xm1(1,1,1,es_e)/phys_a\n         es_right=xm1(lx1,1,1,es_e)/phys_a\n         es_low=ym1(1,1,1,es_e)/phys_a\n         es_high=ym1(1,ly1,1,es_e)/phys_a\n         if (abs(es_low).gt.es_tol.or.\n     $       abs(es_high-1.0d0).gt.es_tol) cycle\n         if (abs(es_left+1.0d0).lt.es_tol.and.\n     $       abs(es_right).lt.es_tol) then\n            es_cut(es_e)=-1\n            es_l=es_l+1\n         elseif (abs(es_left).lt.es_tol.and.\n     $       abs(es_right-1.0d0).lt.es_tol) then\n            es_cut(es_e)=1\n            es_h=es_h+1\n         else\n            cycle\n         endif\n         if (.not.ifrzer(es_e)) es_bad=es_bad+1\nc        Verify linear reference-to-physical maps at the actual\nc        native GLL/GLJ and GL/GJ nodes, not output-file GLL values.\n         do es_j=1,ly1\n         do es_i=1,lx1\n            es_x=es_left+0.5d0*(1.0d0+zgm1(es_i,1))\n            es_y=0.5d0*(1.0d0+zam1(es_j))\n            es_err=max(es_err,\n     $        abs(xm1(es_i,es_j,1,es_e)/phys_a-es_x),\n     $        abs(ym1(es_i,es_j,1,es_e)/phys_a-es_y))\n            es_mark(es_i,es_j,1,es_e)=1.0d0\n         enddo\n         enddo\n         do es_j=1,ly2\n         do es_i=1,lx2\n            es_x=es_left+0.5d0*(1.0d0+zgm2(es_i,1))\n            es_y=0.5d0*(1.0d0+zam2(es_j))\n            es_err=max(es_err,\n     $        abs(xm2(es_i,es_j,1,es_e)/phys_a-es_x),\n     $        abs(ym2(es_i,es_j,1,es_e)/phys_a-es_y))\n         enddo\n         enddo\n      enddo\n      es_l=iglsum(es_l,1)\n      es_h=iglsum(es_h,1)\n      es_bad=iglsum(es_bad,1)\n      es_gerr=glmax(es_err,1)\n      if (es_l.ne.1.or.es_h.ne.1.or.es_bad.ne.0.or.\n     $    es_gerr.gt.es_tol) then\n         if (nid.eq.0) write(6,*) \'ES FATAL geometry \',\n     $        es_l,es_h,es_bad,es_gerr\n         call exitt\n      endif\nc     Shared velocity nodes must receive identical prescribed targets.\n      call dsop(es_mark,\'MXA\',lx1,ly1,lz1)\n      if (nid.eq.0) write(6,*) \'ES AFFINE PATCH VERIFIED \',\n     $     es_l,es_h,es_gerr\n      es_done=.true.\n      return\n      end\n\n      subroutine es_lagrange(es_n,es_nodes,es_x,es_l,es_d)\nc     Product form evaluates endpoints without division by x-node.\n      integer es_n,es_i,es_j,es_k\n      real es_nodes(es_n),es_x,es_l(es_n),es_d(es_n)\n      real es_prod,es_den\n      do es_i=1,es_n\n         es_l(es_i)=1.0d0\n         es_d(es_i)=0.0d0\n         do es_j=1,es_n\n            if (es_i.eq.es_j) cycle\n            es_l(es_i)=es_l(es_i)*(es_x-es_nodes(es_j))/\n     $        (es_nodes(es_i)-es_nodes(es_j))\n         enddo\n         do es_k=1,es_n\n            if (es_k.eq.es_i) cycle\n            es_prod=1.0d0\n            es_den=es_nodes(es_i)-es_nodes(es_k)\n            do es_j=1,es_n\n               if (es_j.eq.es_i.or.es_j.eq.es_k) cycle\n               es_prod=es_prod*(es_x-es_nodes(es_j))/\n     $          (es_nodes(es_i)-es_nodes(es_j))\n            enddo\n            es_d(es_i)=es_d(es_i)+es_prod/es_den\n         enddo\n      enddo\n      return\n      end\n\n      subroutine es_audit(es_phase,es_u,es_v)\nc     Noninvasive physical-coordinate interpolation of the ACTUAL\nc     velocity arrays on both axis-adjacent elements, not Lamb values.\nc     Every PCORR before/after and every completed timestep.\n      include \'SIZE\'\n      include \'TOTAL\'\n      integer es_ns\n      parameter(es_ns=131)\n      character*(*) es_phase\n      real es_u(lx1,ly1,lz1,lelv),es_v(lx1,ly1,lz1,lelv)\n      integer es_cut(lelv)\n      common /es_geom_i/ es_cut\n      real u_bc_cage(lx1,ly1,lz1,lelv)\n      real v_bc_cage(lx1,ly1,lz1,lelv)\n      real w_bc_cage(lx1,ly1,lz1,lelv)\n      common /physalis_bc_u/ u_bc_cage,v_bc_cage,w_bc_cage\n      real phys_xp,phys_yp,phys_zp,phys_up,phys_vp,phys_wp\n      real phys_ox,phys_oy,phys_oz,phys_a,phys_rhop\n      common /physalis_particle/ phys_xp,phys_yp,phys_zp,\n     $ phys_up,phys_vp,phys_wp,phys_ox,phys_oy,phys_oz,\n     $ phys_a,phys_rhop\n      real es_mu(es_ns),es_w(es_ns)\n      real es_wx(lx1,es_ns),es_wy(ly1,es_ns)\n      real es_dx(lx1,es_ns),es_dy(ly1,es_ns)\n      real es_px(lx2,es_ns),es_py(ly2,es_ns)\n      real es_nodesx(lx1),es_nodesy(ly1)\n      real es_np_x(lx2),es_np_y(ly2),es_dummy(lx2)\n      integer es_owner(es_ns)\n      integer es_i,es_j,es_e,es_k,es_side,es_nloc,es_ng\n      integer es_fu,es_fd\n      real es_st,es_ct,es_wt,es_gwt,es_zwt,es_rwt\n      real es_uz,es_ur,es_tz,es_tr,es_un,es_ut,es_tn,es_tt\n      real es_n2,es_t2,es_mn,es_mt,es_flux,es_target\n      real es_bn2,es_bt2,es_maxnode,es_pole,es_eq\n      real es_gzz,es_gzr,es_grz,es_grr,es_div,es_pr\n      real es_shear,es_visn,es_luz,es_lur,es_lup,es_lp\n      real es_lun,es_lut,es_rho,es_nu,es_vis,es_rr\n      character*80 es_fname\n      logical es_cached,es_detail\n      save es_cached,es_owner,es_wx,es_wy,es_dx,es_dy,\n     $ es_px,es_py\n      data es_cached /.false./\n      data es_mu /\n     $ -9.99824887947131868d-01,\n     $ -9.99077459977375959d-01,\n     $ -9.97733248625514046d-01,\n     $ -9.95792758534981171d-01,\n     $ -9.93257112900212902d-01,\n     $ -9.90127818491734368d-01,\n     $ -9.86406742724586172d-01,\n     $ -9.82096108435718484d-01,\n     $ -9.77198491463907359d-01,\n     $ -9.71716818747136557d-01,\n     $ -9.65654366431965228d-01,\n     $ -9.59014757853699940d-01,\n     $ -9.51801961341264380d-01,\n     $ -9.44020287830220184d-01,\n     $ -9.35674388277916380d-01,\n     $ -9.26769250878947792d-01,\n     $ -9.17310198080960482d-01,\n     $ -9.07302883401756799d-01,\n     $ -8.96753288049158215d-01,\n     $ -8.85667717345397176d-01,\n     $ -8.74052796958031841d-01,\n     $ -8.61915468939548512d-01,\n     $ -8.49262987577968920d-01,\n     $ -8.36102915060906837d-01,\n     $ -8.22443116955643871d-01,\n     $ -8.08291757507913600d-01,\n     $ -7.93657294762193266d-01,\n     $ -7.78548475506411930d-01,\n     $ -7.62974330044094762d-01,\n     $ -7.46944166797061992d-01,\n     $ -7.30467566741908825d-01,\n     $ -7.13554377683587426d-01,\n     $ -6.96214708369514379d-01,\n     $ -6.78458922447719215d-01,\n     $ -6.60297632272646040d-01,\n     $ -6.41741692562307509d-01,\n     $ -6.22802193910584889d-01,\n     $ -6.03490456158548572d-01,\n     $ -5.83818021628763062d-01,\n     $ -5.63796648226618125d-01,\n     $ -5.43438302412810326d-01,\n     $ -5.22755152051175509d-01,\n     $ -5.01759559136144451d-01,\n     $ -4.80464072404172049d-01,\n     $ -4.58881419833552184d-01,\n     $ -4.37024501037104163d-01,\n     $ -4.14906379552274995d-01,\n     $ -3.92540275033267438d-01,\n     $ -3.69939555349859006d-01,\n     $ -3.47117728597635511d-01,\n     $ -3.24088435024413368d-01,\n     $ -3.00865438877677194d-01,\n     $ -2.77462620177904407d-01,\n     $ -2.53893966422694295d-01,\n     $ -2.30173564226659993d-01,\n     $ -2.06315590902079210d-01,\n     $ -1.82334305985337175d-01,\n     $ -1.58244042714224931d-01,\n     $ -1.34059199461187772d-01,\n     $ -1.09794231127643749d-01,\n     $ -8.54636405045155062d-02,\n     $ -6.10819696041395716d-02,\n     $ -3.66637909687334979d-02,\n     $ -1.22236989606157656d-02,\n     $ 1.22236989606157656d-02,\n     $ 3.66637909687334979d-02,\n     $ 6.10819696041395716d-02,\n     $ 8.54636405045155062d-02,\n     $ 1.09794231127643749d-01,\n     $ 1.34059199461187772d-01,\n     $ 1.58244042714224931d-01,\n     $ 1.82334305985337175d-01,\n     $ 2.06315590902079210d-01,\n     $ 2.30173564226659993d-01,\n     $ 2.53893966422694295d-01,\n     $ 2.77462620177904407d-01,\n     $ 3.00865438877677194d-01,\n     $ 3.24088435024413368d-01,\n     $ 3.47117728597635511d-01,\n     $ 3.69939555349859006d-01,\n     $ 3.92540275033267438d-01,\n     $ 4.14906379552274995d-01,\n     $ 4.37024501037104163d-01,\n     $ 4.58881419833552184d-01,\n     $ 4.80464072404172049d-01,\n     $ 5.01759559136144451d-01,\n     $ 5.22755152051175509d-01,\n     $ 5.43438302412810326d-01,\n     $ 5.63796648226618125d-01,\n     $ 5.83818021628763062d-01,\n     $ 6.03490456158548572d-01,\n     $ 6.22802193910584889d-01,\n     $ 6.41741692562307509d-01,\n     $ 6.60297632272646040d-01,\n     $ 6.78458922447719215d-01,\n     $ 6.96214708369514379d-01,\n     $ 7.13554377683587426d-01,\n     $ 7.30467566741908825d-01,\n     $ 7.46944166797061992d-01,\n     $ 7.62974330044094762d-01,\n     $ 7.78548475506411930d-01,\n     $ 7.93657294762193266d-01,\n     $ 8.08291757507913600d-01,\n     $ 8.22443116955643871d-01,\n     $ 8.36102915060906837d-01,\n     $ 8.49262987577968920d-01,\n     $ 8.61915468939548512d-01,\n     $ 8.74052796958031841d-01,\n     $ 8.85667717345397176d-01,\n     $ 8.96753288049158215d-01,\n     $ 9.07302883401756799d-01,\n     $ 9.17310198080960482d-01,\n     $ 9.26769250878947792d-01,\n     $ 9.35674388277916380d-01,\n     $ 9.44020287830220184d-01,\n     $ 9.51801961341264380d-01,\n     $ 9.59014757853699940d-01,\n     $ 9.65654366431965228d-01,\n     $ 9.71716818747136557d-01,\n     $ 9.77198491463907359d-01,\n     $ 9.82096108435718484d-01,\n     $ 9.86406742724586172d-01,\n     $ 9.90127818491734368d-01,\n     $ 9.93257112900212902d-01,\n     $ 9.95792758534981171d-01,\n     $ 9.97733248625514046d-01,\n     $ 9.99077459977375959d-01,\n     $ 9.99824887947131868d-01,\n     $ -1.00000000000000000d+00,\n     $ 0.00000000000000000d+00,\n     $ 1.00000000000000000d+00 /\n      data es_w /\n     $ 4.49380960298404147d-04,\n     $ 1.04581267933950297d-03,\n     $ 1.64250301866730340d-03,\n     $ 2.23828843096273962d-03,\n     $ 2.83275147145872199d-03,\n     $ 3.42552604091056825d-03,\n     $ 4.01625498373917988d-03,\n     $ 4.60458425670373043d-03,\n     $ 5.19016183267665202d-03,\n     $ 5.77263754286585270d-03,\n     $ 6.35166316170744389d-03,\n     $ 6.92689256689850950d-03,\n     $ 7.49798192563454289d-03,\n     $ 8.06458989048577067d-03,\n     $ 8.62637779861659751d-03,\n     $ 9.18300987166068700d-03,\n     $ 9.73415341500703107d-03,\n     $ 1.02794790158322342d-02,\n     $ 1.08186607395027966d-02,\n     $ 1.13513763240806077d-02,\n     $ 1.18773073727399328d-02,\n     $ 1.23961395439505049d-02,\n     $ 1.29075627392674711d-02,\n     $ 1.34112712886163034d-02,\n     $ 1.39069641329518101d-02,\n     $ 1.43943450041667202d-02,\n     $ 1.48731226021473258d-02,\n     $ 1.53430107688651927d-02,\n     $ 1.58037286593990939d-02,\n     $ 1.62550009097849994d-02,\n     $ 1.66965578015889869d-02,\n     $ 1.71281354231112813d-02,\n     $ 1.75494758271174701d-02,\n     $ 1.79603271850086489d-02,\n     $ 1.83604439373312479d-02,\n     $ 1.87495869405446582d-02,\n     $ 1.91275236099508784d-02,\n     $ 1.94940280587064980d-02,\n     $ 1.98488812328307986d-02,\n     $ 2.01918710421298241d-02,\n     $ 2.05227924869600224d-02,\n     $ 2.08414477807510046d-02,\n     $ 2.11476464682212456d-02,\n     $ 2.14412055392082697d-02,\n     $ 2.17219495380519753d-02,\n     $ 2.19897106684603418d-02,\n     $ 2.22443288937996114d-02,\n     $ 2.24856520327448087d-02,\n     $ 2.27135358502363396d-02,\n     $ 2.29278441436866626d-02,\n     $ 2.31284488243868984d-02,\n     $ 2.33152299940625821d-02,\n     $ 2.34880760165357520d-02,\n     $ 2.36468835844474909d-02,\n     $ 2.37915577810032391d-02,\n     $ 2.39220121367033217d-02,\n     $ 2.40381686810238887d-02,\n     $ 2.41399579890191444d-02,\n     $ 2.42273192228150934d-02,\n     $ 2.43002001679717000d-02,\n     $ 2.43585572646904877d-02,\n     $ 2.44023556338494388d-02,\n     $ 2.44315690978498777d-02,\n     $ 2.44461801962623446d-02,\n     $ 2.44461801962623446d-02,\n     $ 2.44315690978498777d-02,\n     $ 2.44023556338494388d-02,\n     $ 2.43585572646904877d-02,\n     $ 2.43002001679717000d-02,\n     $ 2.42273192228150934d-02,\n     $ 2.41399579890191444d-02,\n     $ 2.40381686810238887d-02,\n     $ 2.39220121367033217d-02,\n     $ 2.37915577810032391d-02,\n     $ 2.36468835844474909d-02,\n     $ 2.34880760165357520d-02,\n     $ 2.33152299940625821d-02,\n     $ 2.31284488243868984d-02,\n     $ 2.29278441436866626d-02,\n     $ 2.27135358502363396d-02,\n     $ 2.24856520327448087d-02,\n     $ 2.22443288937996114d-02,\n     $ 2.19897106684603418d-02,\n     $ 2.17219495380519753d-02,\n     $ 2.14412055392082697d-02,\n     $ 2.11476464682212456d-02,\n     $ 2.08414477807510046d-02,\n     $ 2.05227924869600224d-02,\n     $ 2.01918710421298241d-02,\n     $ 1.98488812328307986d-02,\n     $ 1.94940280587064980d-02,\n     $ 1.91275236099508784d-02,\n     $ 1.87495869405446582d-02,\n     $ 1.83604439373312479d-02,\n     $ 1.79603271850086489d-02,\n     $ 1.75494758271174701d-02,\n     $ 1.71281354231112813d-02,\n     $ 1.66965578015889869d-02,\n     $ 1.62550009097849994d-02,\n     $ 1.58037286593990939d-02,\n     $ 1.53430107688651927d-02,\n     $ 1.48731226021473258d-02,\n     $ 1.43943450041667202d-02,\n     $ 1.39069641329518101d-02,\n     $ 1.34112712886163034d-02,\n     $ 1.29075627392674711d-02,\n     $ 1.23961395439505049d-02,\n     $ 1.18773073727399328d-02,\n     $ 1.13513763240806077d-02,\n     $ 1.08186607395027966d-02,\n     $ 1.02794790158322342d-02,\n     $ 9.73415341500703107d-03,\n     $ 9.18300987166068700d-03,\n     $ 8.62637779861659751d-03,\n     $ 8.06458989048577067d-03,\n     $ 7.49798192563454289d-03,\n     $ 6.92689256689850950d-03,\n     $ 6.35166316170744389d-03,\n     $ 5.77263754286585270d-03,\n     $ 5.19016183267665202d-03,\n     $ 4.60458425670373043d-03,\n     $ 4.01625498373917988d-03,\n     $ 3.42552604091056825d-03,\n     $ 2.83275147145872199d-03,\n     $ 2.23828843096273962d-03,\n     $ 1.64250301866730340d-03,\n     $ 1.04581267933950297d-03,\n     $ 4.49380960298404147d-04,\n     $ 0.00000000000000000d+00,\n     $ 0.00000000000000000d+00,\n     $ 0.00000000000000000d+00 /\n\n      if (istep.le.0) return\n      call es_setup\n      if (.not.es_cached) then\n         call izero(es_owner,es_ns)\n         es_nloc=0\n         do es_k=1,es_ns\n            es_ct=es_mu(es_k)\n            es_st=sqrt(max(0.0d0,1.0d0-es_ct*es_ct))\n            es_side=1\n            if (es_ct.lt.0.0d0) es_side=-1\n            do es_e=1,nelv\n               if (es_cut(es_e).ne.es_side) cycle\n               es_owner(es_k)=es_e\n               es_nloc=es_nloc+1\n               do es_i=1,lx1\n                  es_nodesx(es_i)=xm1(es_i,1,1,es_e)/phys_a\n               enddo\n               do es_j=1,ly1\n                  es_nodesy(es_j)=ym1(1,es_j,1,es_e)/phys_a\n               enddo\n               do es_i=1,lx2\n                  es_np_x(es_i)=xm2(es_i,1,1,es_e)/phys_a\n               enddo\n               do es_j=1,ly2\n                  es_np_y(es_j)=ym2(1,es_j,1,es_e)/phys_a\n               enddo\n               call es_lagrange(lx1,es_nodesx,es_ct,\n     $           es_wx(1,es_k),es_dx(1,es_k))\n               call es_lagrange(ly1,es_nodesy,es_st,\n     $           es_wy(1,es_k),es_dy(1,es_k))\n               call es_lagrange(lx2,es_np_x,es_ct,\n     $           es_px(1,es_k),es_dummy)\n               call es_lagrange(ly2,es_np_y,es_st,\n     $           es_py(1,es_k),es_dummy)\n            enddo\n         enddo\n         es_ng=iglsum(es_nloc,1)\n         if (es_ng.ne.es_ns) then\n            if (nid.eq.0) write(6,*) \'ES FATAL sample count \',es_ng\n            call exitt\n         endif\n         es_cached=.true.\n      endif\n      es_detail=es_phase.eq.\'FINAL\'.and.\n     $ (istep.eq.1.or.mod(istep,10000).eq.0.or.lastep.eq.1)\n      es_n2=0.0d0\n      es_t2=0.0d0\n      es_mn=0.0d0\n      es_mt=0.0d0\n      es_flux=0.0d0\n      es_bn2=0.0d0\n      es_bt2=0.0d0\n      es_pole=0.0d0\n      es_eq=0.0d0\n      es_maxnode=0.0d0\n      es_rho=max(abs(param(1)),1.0d-30)\n      es_vis=abs(param(2))\n      es_nu=es_vis/es_rho\n      if (es_detail) then\n         write(es_fname,\'("es_native_r",I5.5,"_t",I6.6,".dat")\')\n     $      nid,istep\n         open(newunit=es_fd,file=es_fname,status=\'replace\')\n         write(es_fd,\'(A)\')\n     $    \'# step id mu w un ut lamb_un lamb_ut p lamb_p \'//\n     $    \'shear normal_traction div uz ur gzz gzr grz grr\'\n      endif\n      do es_e=1,nelv\n         if (es_cut(es_e).eq.0) cycle\n         do es_j=1,ly1\n         do es_i=1,lx1\n            es_maxnode=max(es_maxnode,\n     $       abs(es_u(es_i,es_j,1,es_e)-\n     $           u_bc_cage(es_i,es_j,1,es_e)),\n     $       abs(es_v(es_i,es_j,1,es_e)-\n     $           v_bc_cage(es_i,es_j,1,es_e)))\n         enddo\n         enddo\n      enddo\n      do es_k=1,es_ns\n         es_e=es_owner(es_k)\n         if (es_e.eq.0) cycle\n         es_ct=es_mu(es_k)\n         es_st=sqrt(max(0.0d0,1.0d0-es_ct*es_ct))\n         es_uz=0.0d0\n         es_ur=0.0d0\n         es_tz=0.0d0\n         es_tr=0.0d0\n         es_gzz=0.0d0\n         es_gzr=0.0d0\n         es_grz=0.0d0\n         es_grr=0.0d0\n         do es_j=1,ly1\n         do es_i=1,lx1\n            es_wt=es_wx(es_i,es_k)*es_wy(es_j,es_k)\n            es_uz=es_uz+es_wt*es_u(es_i,es_j,1,es_e)\n            es_ur=es_ur+es_wt*es_v(es_i,es_j,1,es_e)\n            es_tz=es_tz+es_wt*u_bc_cage(es_i,es_j,1,es_e)\n            es_tr=es_tr+es_wt*v_bc_cage(es_i,es_j,1,es_e)\n            if (es_detail) then\n               es_zwt=es_dx(es_i,es_k)*es_wy(es_j,es_k)/phys_a\n               es_rwt=es_wx(es_i,es_k)*es_dy(es_j,es_k)/phys_a\n               es_gzz=es_gzz+es_zwt*es_u(es_i,es_j,1,es_e)\n               es_gzr=es_gzr+es_rwt*es_u(es_i,es_j,1,es_e)\n               es_grz=es_grz+es_zwt*es_v(es_i,es_j,1,es_e)\n               es_grr=es_grr+es_rwt*es_v(es_i,es_j,1,es_e)\n            endif\n         enddo\n         enddo\n         es_un=es_ct*es_uz+es_st*es_ur\n         es_ut=-es_st*es_uz+es_ct*es_ur\n         es_tn=es_ct*es_tz+es_st*es_tr\n         es_tt=-es_st*es_tz+es_ct*es_tr\n         es_gwt=0.5d0*es_w(es_k)\n         es_n2=es_n2+es_gwt*es_un**2\n         es_t2=es_t2+es_gwt*es_ut**2\n         es_bn2=es_bn2+es_gwt*es_tn**2\n         es_bt2=es_bt2+es_gwt*es_tt**2\n         es_flux=es_flux+es_gwt*es_un\n         es_mn=max(es_mn,abs(es_un))\n         es_mt=max(es_mt,abs(es_ut))\n         if (es_k.eq.129.or.es_k.eq.131)\n     $      es_pole=max(es_pole,abs(es_un),abs(es_ut))\n         if (es_k.eq.130)\n     $      es_eq=max(es_eq,abs(es_un),abs(es_ut))\n         if (es_detail) then\n            es_pr=0.0d0\n            do es_j=1,ly2\n            do es_i=1,lx2\n               es_pr=es_pr+es_px(es_i,es_k)*es_py(es_j,es_k)*\n     $              pr(es_i,es_j,1,es_e)\n            enddo\n            enddo\n            es_shear=es_vis*(2*es_ct*es_st*(es_grr-es_gzz)+\n     $        (es_ct**2-es_st**2)*(es_gzr+es_grz))\n            es_visn=2*es_vis*(es_ct**2*es_gzz+\n     $        es_st**2*es_grr+es_ct*es_st*(es_gzr+es_grz))\n            if (es_st.gt.1.0d-12) then\n               es_div=es_gzz+es_grr+es_ur/(phys_a*es_st)\n            else\n               es_div=es_gzz+2*es_grr\n            endif\n            call s35ad_axisym8_vel(phys_a*es_st,0.0d0,\n     $         phys_a*es_ct,phys_a,phys_a,es_nu,\n     $         es_lur,es_lup,es_luz)\n            call s35ad_axisym8_press(phys_a*es_st,0.0d0,\n     $         phys_a*es_ct,phys_a,phys_a,es_lp)\n            es_lun=es_ct*es_luz+es_st*es_lur\n            es_lut=-es_st*es_luz+es_ct*es_lur\n            write(es_fd,\'(2I9,1x,1p17e24.15)\')\n     $        istep,es_k,es_ct,es_w(es_k),es_un,es_ut,\n     $        es_lun,es_lut,es_pr,es_lp,es_shear,es_visn-es_pr,\n     $        es_div,es_uz,es_ur,es_gzz,es_gzr,es_grz,es_grr\n         endif\n      enddo\n      if (es_detail) close(es_fd)\n      es_n2=glsum(es_n2,1)\n      es_t2=glsum(es_t2,1)\n      es_bn2=glsum(es_bn2,1)\n      es_bt2=glsum(es_bt2,1)\n      es_flux=glsum(es_flux,1)\n      es_mn=glmax(es_mn,1)\n      es_mt=glmax(es_mt,1)\n      es_pole=glmax(es_pole,1)\n      es_eq=glmax(es_eq,1)\n      es_maxnode=glmax(es_maxnode,1)\n      if (nid.eq.0) then\n         open(newunit=es_fu,file=\'es_surface_history.dat\',\n     $     status=\'unknown\',position=\'append\')\n         write(es_fu,\'(A,1x,I9,1x,1p11e24.15)\')\n     $     es_phase,istep,time,sqrt(es_n2),sqrt(es_t2),\n     $     es_mn,es_mt,es_flux,sqrt(es_bn2),sqrt(es_bt2),\n     $     es_maxnode,es_pole,es_eq\n         close(es_fu)\n      endif\n      return\n      end\n\n      subroutine es_native_extract(es_n,es_mu,es_rs,\n     $ es_outz,es_outr,es_outp)\nc     Native GLL/GLJ velocity and GL/GJ pressure on verified affine\nc     rectangles. Corrects the known GLL-only findpts sampling risk.\nc     This is the HN3 coefficient sampling operation, not wall forcing.\n      include \'SIZE\'\n      include \'TOTAL\'\n      integer es_n\n      real es_mu(es_n),es_rs,es_outz(es_n),es_outr(es_n),\n     $ es_outp(es_n)\n      integer es_owner(48),es_i,es_j,es_e,es_k,es_count,es_bad\n      real es_wx(lx1,48),es_wy(ly1,48)\n      real es_px(lx2,48),es_py(ly2,48)\n      real es_xn(lx1),es_yn(ly1),es_xp(lx2),es_yp(ly2)\n      real es_d1(lx1),es_d2(lx2),es_work(48)\n      real es_a,es_b,es_c,es_d,es_x,es_y,es_xq,es_yq\n      real es_xref,es_yref,es_tol,es_err,es_gerr,es_w\n      real es_saved_rs,es_test,es_expected\n      integer es_m,es_dir\n      logical es_cached\n      save es_cached,es_owner,es_wx,es_wy,es_px,es_py\n      save es_saved_rs\n      data es_cached /.false./\n      if (es_n.ne.48) then\n         if (nid.eq.0) write(6,*) \'ES FATAL extraction count\'\n         call exitt\n      endif\n      if (es_cached) then\n         if (abs(es_rs-es_saved_rs).gt.1.0d-13) then\n            if (nid.eq.0) write(6,*) \'ES FATAL changed sample radius\'\n            call exitt\n         endif\n      else\n         call izero(es_owner,es_n)\n         es_bad=0\n         es_err=0.0d0\n         es_tol=1.0d-12\n         do es_k=1,es_n\n            es_xq=es_rs*es_mu(es_k)\n            es_yq=es_rs*sqrt(max(0.0d0,1.0d0-es_mu(es_k)**2))\n            es_count=0\n            do es_e=1,nelv\n               es_a=xm1(1,1,1,es_e)\n               es_b=xm1(lx1,1,1,es_e)\n               es_c=ym1(1,1,1,es_e)\n               es_d=ym1(1,ly1,1,es_e)\n               if (es_xq.lt.es_a-es_tol.or.\n     $             es_xq.gt.es_b+es_tol.or.\n     $             es_yq.lt.es_c-es_tol.or.\n     $             es_yq.gt.es_d+es_tol) cycle\n               es_count=es_count+1\n               es_owner(es_k)=es_e\n               do es_j=1,ly1\n               do es_i=1,lx1\n                  es_xref=zgm1(es_i,1)\n                  es_yref=zgm1(es_j,2)\n                  if (ifrzer(es_e)) es_yref=zam1(es_j)\n                  es_x=es_a+(es_b-es_a)*0.5d0*(1.0d0+es_xref)\n                  es_y=es_c+(es_d-es_c)*0.5d0*(1.0d0+es_yref)\n                  es_err=max(es_err,\n     $              abs(xm1(es_i,es_j,1,es_e)-es_x),\n     $              abs(ym1(es_i,es_j,1,es_e)-es_y))\n               enddo\n               enddo\n               do es_j=1,ly2\n               do es_i=1,lx2\n                  es_xref=zgm2(es_i,1)\n                  es_yref=zgm2(es_j,2)\n                  if (ifrzer(es_e)) es_yref=zam2(es_j)\n                  es_x=es_a+(es_b-es_a)*0.5d0*(1.0d0+es_xref)\n                  es_y=es_c+(es_d-es_c)*0.5d0*(1.0d0+es_yref)\n                  es_err=max(es_err,\n     $              abs(xm2(es_i,es_j,1,es_e)-es_x),\n     $              abs(ym2(es_i,es_j,1,es_e)-es_y))\n               enddo\n               enddo\n               do es_i=1,lx1\n                  es_xn(es_i)=xm1(es_i,1,1,es_e)\n               enddo\n               do es_j=1,ly1\n                  es_yn(es_j)=ym1(1,es_j,1,es_e)\n               enddo\n               do es_i=1,lx2\n                  es_xp(es_i)=xm2(es_i,1,1,es_e)\n               enddo\n               do es_j=1,ly2\n                  es_yp(es_j)=ym2(1,es_j,1,es_e)\n               enddo\n               call es_lagrange(lx1,es_xn,es_xq,\n     $          es_wx(1,es_k),es_d1)\n               call es_lagrange(ly1,es_yn,es_yq,\n     $          es_wy(1,es_k),es_d1)\n               call es_lagrange(lx2,es_xp,es_xq,\n     $          es_px(1,es_k),es_d2)\n               call es_lagrange(ly2,es_yp,es_yq,\n     $          es_py(1,es_k),es_d2)\nc              Verify all univariate monomials through native degree.\n               do es_dir=1,4\n                  do es_m=0,lx1-1\n                     if (es_dir.ge.3.and.es_m.ge.lx2) cycle\n                     es_test=0.0d0\n                     if (es_dir.eq.1) then\n                        do es_i=1,lx1\n                           es_test=es_test+es_wx(es_i,es_k)*\n     $                         (es_xn(es_i)/es_rs)**es_m\n                        enddo\n                        es_expected=(es_xq/es_rs)**es_m\n                     elseif (es_dir.eq.2) then\n                        do es_i=1,ly1\n                           es_test=es_test+es_wy(es_i,es_k)*\n     $                         (es_yn(es_i)/es_rs)**es_m\n                        enddo\n                        es_expected=(es_yq/es_rs)**es_m\n                     elseif (es_dir.eq.3) then\n                        do es_i=1,lx2\n                           es_test=es_test+es_px(es_i,es_k)*\n     $                         (es_xp(es_i)/es_rs)**es_m\n                        enddo\n                        es_expected=(es_xq/es_rs)**es_m\n                     else\n                        do es_i=1,ly2\n                           es_test=es_test+es_py(es_i,es_k)*\n     $                         (es_yp(es_i)/es_rs)**es_m\n                        enddo\n                        es_expected=(es_yq/es_rs)**es_m\n                     endif\n                     if (abs(es_test-es_expected).gt.1.0d-10)\n     $                  es_bad=es_bad+1\n                  enddo\n               enddo\n            enddo\n            es_count=iglsum(es_count,1)\n            if (es_count.ne.1) es_bad=es_bad+1\n         enddo\n         es_bad=iglsum(es_bad,1)\n         es_gerr=glmax(es_err,1)\n         if (es_bad.ne.0.or.es_gerr.gt.1.0d-10) then\n            if (nid.eq.0) write(6,*) \'ES FATAL sample geometry \',\n     $        es_bad,es_gerr\n            call exitt\n         endif\n         es_saved_rs=es_rs\n         es_cached=.true.\n         if (nid.eq.0) write(6,*) \'ES NATIVE HN3 SAMPLING \',\n     $     es_n,es_rs,es_gerr\n      endif\n      call rzero(es_outz,es_n)\n      call rzero(es_outr,es_n)\n      call rzero(es_outp,es_n)\n      do es_k=1,es_n\n         es_e=es_owner(es_k)\n         if (es_e.eq.0) cycle\n         do es_j=1,ly1\n         do es_i=1,lx1\n            es_w=es_wx(es_i,es_k)*es_wy(es_j,es_k)\n            es_outz(es_k)=es_outz(es_k)+es_w*vx(es_i,es_j,1,es_e)\n            es_outr(es_k)=es_outr(es_k)+es_w*vy(es_i,es_j,1,es_e)\n         enddo\n         enddo\n         do es_j=1,ly2\n         do es_i=1,lx2\n            es_w=es_px(es_i,es_k)*es_py(es_j,es_k)\n            es_outp(es_k)=es_outp(es_k)+es_w*pr(es_i,es_j,1,es_e)\n         enddo\n         enddo\n      enddo\n      call gop(es_outz,es_work,\'+  \',es_n)\n      call gop(es_outr,es_work,\'+  \',es_n)\n      call gop(es_outp,es_work,\'+  \',es_n)\n      return\n      end\n'

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""): h.update(b)
    return h.hexdigest()

def once(s,a,b):
    if s.count(a)!=1: raise ValueError("anchor mismatch: "+a)
    return s.replace(a,b,1)

def section(s,name):
    a=s.index("      subroutine "+name+"\n")
    b=s.index("\n      end\n",a)+len("\n      end\n")
    return a,b,s[a:b]

def patch(usr,nv,np):
    a,b,r=section(usr,"s35ad_axisym8_update")
    r=once(r,"      real s35pi\n","""      real s35pi
      real ne_z(s35ng),ne_r(s35ng),ne_p(s35ng)
      integer ne_k,ne_unit
""")
    # Legacy sampling retained for paired same-field diagnostics.
    hook="""      call es_native_extract(s35ng,s35gx,s35rs,
     $     ne_z,ne_r,ne_p)
      if (nid.eq.0.and.(istep.le.10.or.
     $    mod(istep,1000).eq.0.or.lastep.eq.1)) then
         open(newunit=ne_unit,file='ne_samples.dat',
     $        status='unknown',position='append')
         do ne_k=1,s35ng
            write(ne_unit,'(2I9,1x,1p9e25.16)')
     $        istep,ne_k,time,s35gx(ne_k),s35gw(ne_k),
     $        s35uz(ne_k),s35ur(ne_k),s35pp(ne_k),
     $        ne_z(ne_k),ne_r(ne_k),ne_p(ne_k)
         enddo
         close(ne_unit)
      endif
"""
    if nv: hook+="      call copy(s35uz,ne_z,s35ng)\n      call copy(s35ur,ne_r,s35ng)\n"
    if np: hook+="      call copy(s35pp,ne_p,s35ng)\n"
    r=once(r,"\n      s35pbar=0.0", "\n"+hook+"\n      s35pbar=0.0")
    # Record every committed update, same formulas and beta.
    r=once(r,"      if (nid.eq.0 .and.\n     $   (istep.eq.1 .or. mod(istep,1000).eq.0)) then",
       """      if (nid.eq.0) then
         open(newunit=ne_unit,file='ne_coeff_history.dat',
     $        status='unknown',position='append')
         do ne_k=1,3
            write(ne_unit,'(2I9,1x,1p6e25.16)')
     $        istep,ne_k,time,beta_coeff,s35pr8(ne_k),
     $        s35fr8(ne_k),s35p8(ne_k),s35f8(ne_k)
         enddo
         close(ne_unit)
      endif
      if (nid.eq.0 .and.
     $   (istep.eq.1 .or. mod(istep,1000).eq.0)) then""")
    usr=usr[:a]+r+usr[b:]
    a,b,r=section(usr,"userchk")
    r=once(r,"c     Stock Nek5000 Physalis port: no LPM particle solver is called.",
           "      if (istep.gt.0) call es_audit('FINAL',vx,vy)\n"+
           "c     Stock Nek5000 Physalis port: no LPM particle solver is called.")
    usr=usr[:a]+r+usr[b:]
    return usr+"\n"+FORTRAN

def prepare(src,root):
    src=src.resolve();root=root.resolve()
    if root.exists(): raise FileExistsError(root)
    if any(c.isspace() for c in str(root)): raise ValueError("Whitespace in run path")
    for f,h in HASHES.items():
        if sha(src/f)!=h: raise ValueError("A03 source mismatch: "+f)
    for f in ("set.slurm","makenek","prepare_mesh.sh","postprocess_Q6_diag.py","README_Q6_Diagnostic.md","STAGE12"):
        if not (src/f).is_file(): raise FileNotFoundError(src/f)
    sl=(src/"set.slurm").read_text()
    for k in ("#SBATCH --nodes=1","#SBATCH --ntasks=16","#SBATCH --ntasks-per-node=16","#SBATCH --time=24:00:00"):
        if k not in sl.splitlines(): raise ValueError("Unexpected Slurm layout: "+k)
    sl=once(sl,"echo N | bash ./makenek set",
        '( flock -x 9; echo N | bash ./makenek set ) 9>"$NEK_BASE/.nekphysalis_build.lock"')
    sl=once(sl,'bash ./prepare_mesh.sh','bash ./prepare_mesh.sh\nsha256sum -c NE_INPUT_SHA256.txt || fail "source changed"')
    sl=once(sl,'test -f drag.dat || fail "missing drag.dat"',
        '''test -s es_surface_history.dat || fail "missing surface history"
awk '$1=="FINAL" {n++; if ($2!=n) bad=1} END{exit !(n==40000&&!bad)}' es_surface_history.dat || fail "incomplete surface history"
test -s set0.f00004 || fail "missing final field"
printf 'CFD_COMPLETE\\n' > NE_COMPLETE
test -f drag.dat || fail "missing drag.dat"''')
    usr=(src/"set.usr").read_text()
    prepared=[(name,v,p,patch(usr,v,p)) for name,v,p in CASES]
    root.mkdir(parents=True)
    manifest=[]
    for name,v,p,s in prepared:
        d=root/name;d.mkdir()
        for f in src.iterdir():
            if f.is_file() and (f.name in {"SIZE","STAGE12","makenek","makefile"} or f.suffix in {".sh",".py",".box",".re2",".ma2",".map",".rea",".usr",".par",".slurm",".h",".inc",".md",".cfg",".txt"}):
                shutil.copy2(f,d/f.name)
        shutil.copytree(src/"ACTIVE_CORE_BK/core",d/"ACTIVE_CORE_BK/core")
        (d/"set.usr").write_text(s)
        (d/"set.slurm").write_text(sl)
        (d/"NE_INPUT_SHA256.txt").write_text("".join(f"{sha(d/f)}  {f}\n" for f in HASHES))
        subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
        manifest.append(dict(case=name,native_velocity=v,native_pressure=p,source=str(src),q_over_a=1.14,P=6,HN=3,steps=40000,dt=2e-5,ranks=16,core_unchanged=True,usr_sha=sha(d/"set.usr")))
        print("READY",d)
    (root/"manifest.json").write_text(json.dumps(manifest,indent=2))
    submit="""#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
touch jobs.tsv
for c in %s; do
  if grep -q "^${c}[[:space:]]" jobs.tsv; then
    echo "SKIP already submitted: $c"; continue
  fi
  [[ ! -e "$c/.nek_uniformmesh" && ! -e "$c/nek5000" ]] || { echo "Nonfresh $c" >&2; exit 2; }
  jid=$(cd "$c" && sbatch --parsable set.slurm)
  printf '%%s\\t%%s\\n' "$c" "$jid" | tee -a jobs.tsv
done
"""%" ".join(c[0] for c in CASES)
    (root/"submit_all.sh").write_text(submit)
    (root/"submit_all.sh").chmod(0o755)
    subprocess.run(["bash","-n",str(root/"submit_all.sh")],check=True)

def analyze(root):
    rows=[]
    for name,_,_ in CASES:
        d=root/name
        vals=[]; malformed=0
        f=d/"es_surface_history.dat"
        if f.exists():
            for l in f.read_text().splitlines():
                a=l.split()
                try:
                    if a[0]!="FINAL": continue
                    x=[float(z.replace("D","E")) for z in a[1:]]
                    if len(x)!=12 or not all(math.isfinite(z) for z in x): raise ValueError()
                    vals.append(x)
                except (ValueError,IndexError): malformed+=1
        complete=(d/"NE_COMPLETE").exists() and [v[0] for v in vals]==list(range(1,40001)) and not malformed
        row=dict(case=name,complete=complete,records=len(vals),malformed=malformed)
        if vals:
            x=vals[-1]
            row.update(step=int(x[0]),time=x[1],normal_rms=x[2],tangent_rms=x[3],normal_mse=x[2]**2,tangent_mse=x[3]**2,normal_L2=x[2]*math.sqrt(4*math.pi*.005**2),tangent_L2=x[3]*math.sqrt(4*math.pi*.005**2),normal_max=x[4],tangent_max=x[5],peak_normal_rms=max(v[2] for v in vals),peak_tangent_rms=max(v[3] for v in vals))
        rows.append(row)
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with (root/"NE_COMPARISON.csv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
    paired=[]
    for name,_,_ in CASES:
        f=root/name/"ne_samples.dat"
        if not f.exists(): continue
        group=[]
        def summarize(g):
            if len(g)!=48 or [int(z[1]) for z in g]!=list(range(1,49)): return
            w=[z[4] for z in g]; ws=sum(w)
            if ws<=0:return
            dz=[z[8]-z[5] for z in g]
            dr=[z[9]-z[6] for z in g]
            dp=[z[10]-z[7] for z in g]
            avg=sum(a*b for a,b in zip(w,dp))/ws
            paired.append(dict(case=name,step=int(g[0][0]),time=g[0][2],
                 velocity_vector_rms=math.sqrt(sum(a*(b*b+c*c) for a,b,c in zip(w,dz,dr))/ws),
                 velocity_component_max=max(max(map(abs,dz)),max(map(abs,dr))),
                 pressure_gauge_free_rms=math.sqrt(sum(a*(b-avg)**2 for a,b in zip(w,dp))/ws),
                 pressure_gauge_free_max=max(abs(b-avg) for b in dp),pressure_mean_difference=avg))
        for l in f.read_text().splitlines():
            try:
                z=[float(a.replace("D","E")) for a in l.split()]
                if len(z)!=11 or not all(math.isfinite(a) for a in z):continue
            except ValueError:continue
            if int(z[1])==1:
                summarize(group);group=[]
            group.append(z)
        summarize(group)
    if paired:
        with (root/"NE_PAIRED_SAMPLING.csv").open("w") as f:
            w=csv.DictWriter(f,fieldnames=list(paired[0]));w.writeheader();w.writerows(paired)
    print(json.dumps(rows,indent=2))

def collect(root,archive,fields):
    with tarfile.open(archive,"w:gz") as t:
        for f in sorted(root.rglob("*")):
            rel=f.relative_to(root)
            if not f.is_file() or any(x in (".nek_uniformmesh","obj","ACTIVE_CORE_BK") for x in rel.parts): continue
            if len(rel.parts)==1 or f.name in {"set.usr","set.par","SIZE","set.slurm","NE_COMPLETE","NE_INPUT_SHA256.txt","build.log"} or f.name.startswith(("ne_","es_","stage","Q6diag","S1","slurm_","drag","logfile")) or (fields and re.fullmatch(r"set0\.f\d{5}",f.name)):
                t.add(f,arcname=str(Path(root.name)/rel))
    print("WROTE",archive)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action",choices=["prepare","analyze","collect"])
    ap.add_argument("--source",type=Path,default=SRC)
    ap.add_argument("--root",type=Path,default=ROOT)
    ap.add_argument("--archive",type=Path,default=Path("NATIVE_EXTRACTION_RESULTS.tar.gz"))
    ap.add_argument("--fields",action="store_true")
    a=ap.parse_args()
    if a.action=="prepare": prepare(a.source,a.root)
    elif a.action=="analyze": analyze(a.root)
    else: collect(a.root,a.archive,a.fields)
if __name__=="__main__": main()