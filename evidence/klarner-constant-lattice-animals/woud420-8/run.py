"""Upper bound on fixed square lattice animals by finite obstacle recurrences."""

import array
import json
from base64 import b85decode
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from zlib import decompress

import numpy as np

# Mathematical input from BakeLab/Epi-results, mathematics/klarner.
# The plain-text alphabet and the source hash are documented in README.md.
SEEDS = decompress(
    b85decode(
        b"c-ri}$8sadk~O@ar>HdzEQUzAfc5q-A_dsr`@hQ{?ta|EBavW<+kLxdtjuQmvLF&ELby2Mf7bQOvMlSet;?4`*6qt5+xq3}mp}Hk{Iz_"
        b"!#?TGruUq;5?aOQV@HOQxFEOS3mSTE~;nEG4*iGfT^qF^jrtiPJgc!>wLWm)Rw^%+IyN(Z2zFz)W-r+aGbQ$HPoawbx{_ibz<7K?W(06"
        b"=5Iu-inAA32aTz+gXKXzZgyq1%_4t*{!lsE4SpIP~Ke48$58swk!Z+<0?QNEF4$6x1fm1`?6mg~L7KJjJXpMC1}&rBCsK1kP8jz^ai-("
        b"o74H1+(Idj5R+eVpj@%bPFdO65Bt$k)oT%7x`YPNkp6as@MA9se(#7T@ljPp^Ex-0D!ib)h>L$_wQO=oI2xpUbVE<tp~_@pY&3$T^iqL"
        b"r<pfx=Yv3d>2CGn_FJbJ-<;7^~ZhZ<EKowsJut7_uVW%ljwDMgKl5U<0Yk$pH+D;;vKrT>C%mfpN$-ipE-RaUPc-n0bjuz;jMg}-zk?~"
        b"&X!M{hMhd=jRswLMjhW&I_bB}2l->Y^T+7c&;j4*Ncl2jWb7E07?trd(Bmq%;|+s=2jHcfl6+8J$7gdG?YMOB%8yQTA9{E2C<8vy`3x5"
        b"tb>&$kdg|qW0v#*UPxO~O(p!-a&o{3eambe#ha`u?MU?9;6YiR4{cD(b;?Z|`=Fot7n^U<&nN0c`9kHj=>--4k-zgvN{-@l>_vLoGEw^"
        b">KmD#<m<&SmS${+Oe3(fGa$4}uiH~JJl^Fn9w7RP)U&pxf6rBg3gw$PL7%W83xDK58>##{XI$GiOQAB&FDa?i@mc^habcD*bceOX&%fh"
        b"cn;(?z|NG1O%lb%}2B8?G~4rgFFVF7p@(Z^ICIK#kM0bKP(IvdgvcImg`bS-;40eJf9nk10otbmilvmsN4Gm9d=PR~gW>&XgI^jlDe5o"
        b"1A&MWo6dMM3Kk%mdZmM`Ql%&fV_3XR0fKSFJ4x%Tt*tpyr3_a*Jvr>b)$Sd<VzZop0BLF<?Q5?!{MCi4#@SF%f4ZKzv&2|dr($;i~%=J"
        b"<Wu@gztSY+PsnlXeK`)k?cZD6FPyw<$K@Ly%juVmLqFyY;l6zM>Xny)oi`y_4(RVR$heX_N%w}Qb$K#LR;wt>$W+E!c?viB=pB<f@UoQ"
        b"3<G7S9150k=SsnNhkKs~o^(78Lr@OpU-W$r`jF)Mi>sR>oF3y)SF7i}Pa=Djj9VQ;%JRW3|<K?28=p<v=V9UJ8e93EjCvhXz<Nf8=%l$"
        b"Z?ksHP<->8^)z+cO6+wRD>zWn=Iwgnt$b&qN<KeWq%WR)u4e)_S`KU7Ys9EYaej(NsE-pMDAL$rMCCR1r$uoDaej!k<rqJUQpRm#O>x`"
        b"b)s2V;jGC*F#%%E&g+cf6MK_0!@(D@b{;(=^C}yy{{s%Wu6&DM)}ozgVu|mCk?zha26zkp?0?z1T&0kGA2v-0gtPL>8xv9e0!OOQ=%D0"
        b"<UQ^Ef<$mmh)>r&0ntFTrRAeM*6E9CL^|xO(q6jAVS&3Lf}1#HdR``x)OEdDcIeU%aX9o1$1<FLzcU_<9v2n4oW1I=*<!`ls|ikL&`g^"
        b"@;!-I{*l{Ij+5;Yc(T38-auz%yE(6jbbIXju2aZ-xxvCn4(kxmZOx46#wa66H<@xSQ;(7A7BU+6JVtkH2D)gx(O1fbhTkd!bjanm`Yh9"
        b"*7OZQJA8y~KBV7A&kULivrxyzvDRM3APfr``U4ADg-W%zzmbJb_7QF-<^hV~eEXif{m#M64Lk_awtsmu6CE!XFAmR$^*UQ32KbdHol|8"
        b"n8otITPc#^fR+~^XOm2W?}Kbu8$w2kmQTkBmII1^~^fZj5S#1PD3U#6)#j}xvv(UZo>hgeQwKpc<d9C1gvnoB<odg?qpcz|?MEYCIB{!"
        b"wNKpDAS)<tEFN3p}+VPc4eU%2$Q~;Vo{1+=sHx_kB4iZ)ArXA&VdOTUo9+tY7weC-^nKBjt}>9ujRDG;d${4Bk?{l>2j|v;B~>UGMajn"
        b"0akTx!j_Xb-b0`j<%hSQi7#C>hd5FpqKZ`V;;sq4qL8(j!fqtI1VYxNqG)0i33ZXsAJ}Ug-(V>q?{04Ls>>g`qgrK=?EO*CECVD+LCuU"
        b"d0r#rM9ZKpqq&T%a*E}_l=)va#uOxBlHZz35I^!QPf?#<$qJKvE(bkZexvIs4Vn4pa3Os4l1t9zNM%*0YmqS$@XlDKP#UpxXjqzPWtkp"
        b"E@Zqs>TuVDmx%7lU@b^Rfw>?D6e`NpV^t#w&|CEipCv5@Mj%BHA5|8g<mH$5)ZSuuR=*6)kB1aw|wEHhI_HC4xlhXyWtdgPbRo|_-a9~"
        b"AAA}#c`6UCtUF<;x<cRYFMyn_}@=olq<>xWTaw>RjaM%wG?fynoQ?U^MQD#M7s7Glt6B8xc{U{blkl&_Uj>g5@&cPp*XmJ`cPPSctu0_"
        b"Co^GE6wQUS&dUG?_3YvR)$A_+2N@&LtLp?T+Q4{3r7}uk=kiL7H#;QMyC4&Cz!_LfWaoweK4rcbK)DL0Mr*1ur<m4~tr<^21x)F!z^E^"
        b"1^_6O!>w@uSxiI=L7HMM6Vr}>PosDbL2usp!K9=n-dp;#!il&C6uOT)s;cWL;GWwx<r<n{#Fw3IE-BH;c|uE^m5O8nz}T3YMF(HOjpKw"
        b"FSoC(N^_DM$u~96%?OKH4oKycI6Tr-F3`$@^>;+^L>G;6wo*Kx3&WI=f(FO-FPvk$!B#%kmyyV82Q6BBw<X}=FC`kJw2Jd^p(=&cEX%4"
        b"j;DPWlgAK&UtKB$vGJtht%c@?+XvbU2kT4-vjiHu1ZxLl1;t8|3!mLy%coC5$B(xa|s!1hyr2y-AV3)OhJ$;YfIs38LEclUXcn{y#BTI"
        b"dODx+75#jO%jMnYc>bn-p@Ryl2?fKR?F^MZy6CyV?$TzU+Mz$Irai`wS$##j84qsv8VubKB!ew|jPvW*-rsOG`PTlM@VwhJjuP+BGyO_"
        b"6C0z3o__d6>QpJ;w%G5TvD`tW1BrbM`*Va4XBui_QUh$eE)9%GJvCyq6E$J~R*FA=VExQ6y{lwqwEN5sfK8mE6nBn@K3IyGmtwXPQyx<"
        b"+p6Xee2W2DZ!`{$L7sY;+t}Qv`!^Sv3TV~Ma)jC3mn~`FkYum;^n%&;f~GwR*5;vvFB!zxQD}A)PnL5-MezTzq*@dY1zg%-=}38FYl6;"
        b"(T3N&&HE{*W$!yb2MWhH8siOK)3R?Ij-_~-S4nuoc~y$xkXOmG<uFeQ$x``sUr(I-%R92)`?QP>9&qr4vC*Vu^-f`4E}XD(A(H2HLZK2"
        b"7)p1hGXqJq1`8}rpjxnv(r{5!2MlQ|b@a1Zim(}NFzenNkQTX2*g)#!0)`+&ebkw0kC_B*3&FM0B^5|+(-_4GsI*aURx7gA$Jj#yBiH%"
        b"wqd(4k=>b{d7?PvKBf9*+rH290xOXtXpbH8oFNtbIX|3P(juM-qOC<^%8r|)K&ixwVPr%>Zd{Zi;8JBxGTuuN|D81P3wQ7$ouvs2s<3h"
        b"0BtXRN=VVFPNna`!g{I_zsraVZJE&ic%(Cfv{Svt#;r@Znu;AYRA(>=OvQuO0Frh8{#|XY3eccf59AP;a`IDEMRLjFF<+rrt!E<i{c?h"
        b"Wo-5c^dYKmWTMpnVzdReQexPi0Jy)dJ_&y^GKSopVpf`R^T%>16FXoDP?VAP`*^_O&{`E17dJv;9a_$^hsB5O7T!{iadG)pbb`U3MH9E"
        b"?SqQGZM})#i-4N^NWCd(N#~(x=z5~N%?=$#9BI)Cz~@jila*VX*VxUvbgV$ObVJX#PWvpB5~G<?9^x)d7ybb}@UMd5Xn%mRsk^2=^bol"
        b"DCaF*P^eg>?Qy+Pqmz@tZbok@k#~)=pNEM#y2l+xTa;Ru46O}}%@)h)#792Cw<wnx#^0_z-_5*YQFIr)zN@3_OQ4(3M`SX`(s_{LDc5-"
        b"D(Po3S4S6*}OGR|q*Ql+G)icUH8SG$(bNdv@+DN)k&glZ4%zx`0=K*mwzLyXF~OMyizCUV4?79u@Z$1_BaT#m+{mYWx|7L?|hTaZC__>"
        b"fRq;CE=l>h<$Dr?RpW%!I)Yye;r~>>8TT8I|X}Nf{<`ONjRAo?$g}*UKg29OqvCq+2+Qa$(n*iaU3dR|J0$rBWC#6Ft=)Zvi_LX!4g?("
        b"b2nU=wv=(zLaf)Qi*Hi5DMcHcpw88MOo(M=7b778fVJv%j_EUbp;+t)HL!<C{JD2C~I_;&t1lnwQwVlUXM~{P5_t9CB!Ko2>LDV-C&sU"
        b"7xOGFUd4j}M5MiBAWx!njRpGC5$KD?0dGi*;)=Z;z@f)pq)qe&<QJjBy3DX4E#w8g-vmPnxo$qFO{_9O&sH1T!UPK?P?RM5UD;b7yYSY"
        b"i7ZA=}!2#QMzyal8$F5d|F;UDzEqD!FC;&u({%snmGR?uC#@`%wOJ!OCfI0I{AmL`TwYDpB1qJn_<-E793=s~4xve`)^xN~Zll*s_Vm-"
        b"UZQv2@;`|k?-?+W{WwZcv_(bd?|*F#TtT@1h%0b2!tkKmh_kN6M=MR}xss~Z6K#6!v#BohktyxaSn>Z83UvzTv6iA`sYj<`t}bkCsOug"
        b"oM~kFYoM%d#)hJEOG*Z26*~=|#74OyjO2%!6#_xaU!BI>iemBTkHCmLs_?>e#uCCbxd=w&;2{%Z|>i(J)!BQ(>GGo0n}f4VRn&0}c}NQ"
        b"LL_T&wyJYBV;HyRluDo#rpb``DGkAx^MK;B}X~ctVk&u1`|!;Ii5ZE^)4GCJ)>2+2XBlXLbrg*7=6Vwb2(`$iFU-*>*bI0sQnE03uTAC"
        b"9{_ay`G;2R@GN_C5^j&8!E|YQ%VmWn5ZL1ZYq9osY3#2njg=eNpWo}>clxhy@3c4BMXekm_4w&!M-T8r!=}5;S`M28X7dAK(=IWEgiR&"
        b"rSpR$$HhuhJ*!1x$VbiW*lSXnUVbceyswE6!T>HjnFYqD>pCoMB`F=>)BuJoFAbKQh`e?!?id*g)HvK6dr8^{H6H;x?a_$n{d=fS(gXJ"
        b"f}rVl>wy`1O|g-zR&u<8D5VblF2Y}zes+Hq4kY^o#dyJ6GEe=ltM(7^w144ZUPZg*Szes<#`V!_lN_o31FdsY1l_pcC;=M&-NrbNEjp`"
        b"0H3vxo8fQT#oR;^AJ`7?3(?g5JAMb>cZ(wF@i1p1t1$fC8VXHFJf})QST=w6D?~3bBFDYy`<s_zds0o7RwN2idGd#jiK;89AlTPuO7eH"
        b"A2o(Q!nR#EM1`y!n}Ym*rzu7OxgMzerQ<{%?m7(Ii%c~T%?l&s%9BS@;u8HLAC!r81K#~S8p>F`}H+}QF1(y=d%59y_OG~!q6r}xr7Cy"
        b"o}{lyHM|VhI9sK7{Rb{okxGLV0J(7{Xk4`2n2Rcn9&4Nlys6{&zSlUDgAjgdt*P4gXr|ka<@sl6rkqd-9!pD)5<&>D+V))VIrKd#R8%z"
        b"e89@cW+AMU!Acg#%*><#TPiPv1nX$<=4wC?m?_H8&?hDZ#bbSiccUc+poS74Wm+3}yAe3NXpfjhHjfsFISj?%RjQ%vYmIj-verG13a2)"
        b"Xq^jaQMc+9Ws;`&W8mCviq_EGC$TS=lkq&&(~y05bKO0}H1D8xPF@J?RG8$uT;QFIw4xmID9y~5FFzA0AW;49~biEuHRxLcNS3d+HMss"
        b"T+-B?O$NW2hA;D&reSuvSsZHdAhG9&p0^hOu7=hRyAR8QgDFOmv^2wq(xCz|E3aBqOF|`tm%Ttpfj=HQ@2&Y^~K5fp+(lE-i;^j7%!n("
        b"Z7ol&6fKFHf=L-B04p~l;N>M2@a2)=*CWx!NXyyf2#bHXy{CRcQ$m0vEyrF^5m#*9iyk~IJQn1Jb6x@FJ<q2K7N!gW^`*N6-;<Bx39V_"
        b";IK=f;>4@lqNKcr=C~}fW-hBi0M2QS%T4wzP%bLX(Q1E==IBQj?}I)bqo@wQNNspJgY~_<cEazY_o%&J-Zy@q0(6z%x4p~vmv`{{q|^B"
        b"wnxkX11W$9U92jAbfad7$pj7geVRn<Pxl$eZj^1!ix3it3Ts^(>x+v9gUH+L{Ayh|P!f|VSQI1~SkM#PERL7;IIxZ(vN5`kHRL5;S$7O"
        b"#P3;y@xvbVJ@zimS2Uo`=h$VEd8<mRj((9KR%p+q_I$+CLPX9sqN)gzP`2!!ORQ(X?U%->=^8DqZ|hTAZ(rd8XHHI{<?G3$l00ELmZ1K"
        b"}PB{E)hIehkK0@V0J%r&v*Fh~ecn>nDV@bfB#*N?SvzN$O|@%MuvTE-1U#<qkfWz=(onMh%Q;`>0I}E;D%AS_G#_s7n<_6d4$Jq^*HG)"
        b"zH?WwDBeFaxkKsoV=vBpsl^%Phmt4v^CD<!UK#*GCT!Fv@oJr&jWQ9gAqk*5q}p(RQvIC+6#hSZF@Sdw($4#37srpXym=h_Xep~E%Jg;"
        b"0PiPU?cE+c7O<Kv>H@ZW;AcMsrO6E8?=N6-33AbH0aKi2I&ii3b^$|+QWvntIj}<@fC?Hs`opCAo7_)9VpwEF2?e*Kbu+cGLf=llg;%a"
        b"{qWW;q_wh)Mx&X+7|B;)_8>WrGbkGGzb!(@U9!ps*o^({BO%TGV#cnD;&SP`yXoN-Hf#rz0RhWoNttXbXBI2MiG==g+IEhKlLm;BNLSr"
        b"cgqeg0EMIB9mYV=ahH21kiawxWp6RkE=u*c0?YlWrp1;&t2%y%h5;(;i6eG}sal8-qXXR^{RClRr3Cu7tWAbqu|##pS6^)zQib1`_f>u"
        b"ID20DwwEUH~BA-r&KM8=xx{r{0Oren>PtF5Rp}2)?4oN-)%#%si(;IzPLA{M^n@%XVLG#b>TsT~qAcr|V}?9h!0@d2yw>BI*oI8GwqFs"
        b"BR=`E6^mPVRxZ5t6WxA3_5_|sX0JWB6j&o-v_*giNUYVw3X2i_3<hlC{D9MjrrQJ1iVc_+vmJAau{D8#1I%M$n9(_2K0C?9j#pYee25e"
        b"eo1h<Bq9fVIy9x`kyJu*NE$Wrl}!}>OyT@??yKF%uL{>jFT9E}P^x{QNQnAHQq>bktETI*w!5hHk0ewQxZUurUy;C4oDnV~8allE@$Nv"
        b"k0l%TY5FR@4B~Ai5Mb{VHTo&CLxi}<+>XG8siw+FrkhINoogyaQG=Gm;6{QA^bl%GPT6TZz6ZZ3EBFOF@l=sfaurkaZ?ysbOtEGR$E2m"
        b")BeekndCJUHNND0Tm;%tS7TjR21NC6eOXr*xuwjx6;DQBU#Y?<x2ipNZ_q$Me=i&U1HsR}Qle5gxvoK-O;Bv*egAC?VbUm)0X!$x5-8;"
        b"j%REGtG<alF7gMOiOWf6=C@MNx0vgtC2EHSh%)&eRd4(n0JQeS3B<P4lb0?UH(@4*1X8YS<pe##1&uUIxyjN@A?A?S!R2E8K@lL=1!0u"
        b"j}3y-%8?rL97_9hWu8>YZs_bS;8ATU(dkhn)xm}4=N=zn)}Q2$*1u-?p&rPpWCg92)t<avG6duAE-A^PeZELwQ%vZZiq5@msQ1l+~j5P"
        b"B+;_6$(!PF^6E%lR^3;1^0KaCGkG^jjbG91;K^IV_Y!DweTtIjp!g$dbwVmACim+)cO%Nj{CJwVOBXLJY`P13ot7m%YhnNaKX+4yCP!I"
        b"f9-$%vWei7^p*#)lTL<wNZI2AvH=?sLB&iiY>Zt^g21L$4!yPSNUn!l-$n3hopx;q23N$dNem)a=p&r+C2j$Qj{pj%!{gvQx&h8{D*6L"
        b"=JMTe-1Rnw7E77A3g6Tx~tbT*t*4y;;1`wZpAtg%wdi(JB!rMtg$q`(LyxEw_kvdWN{FE;$3*@(K|L_H#^CqJIL-Qnvj^*_qTjU;62E_"
        b"27|h%St!$RL2rP{UYKT%pwkV1_n~r4=@3lf!DlSUDPl&>4pQ17YmLmAK+AR~T$Fm!+UjsBp}4TL6_wdOW5(V#&~u!pTt6A*Ca#WV=1%V"
        b"can^;<#BVrzJcN-R`SbK;_wKp&ObY3|{1JEXQtC%@Sdz8oM<|z`kX%n`TddK~g(eqPJM_m)wDI(Hnwet%hs#raG;H3AO0W{ep|$^!sh}"
        b"rq~nPUM+g#wL&GQ4$&JoY5jTu5}vFW-K>heQ~flrDz=)Tnl8KG4VAvdU^RXhG>GYD1fPU<RJ#i<h`=On3UwEx7X?#aUTt<kU!9XhJX<o"
        b"h9fTqf;Lq{+zQwO92Vl9ss9_jN{#AM_VE1V->g(ZzhsxA(_+3f(H&zm$GkJSo-d8VQs%z4s$OU>#0_IR^G6}!kD!-PmVw!kzMoF!hjIe"
        b"Dj-0!XLV+oNpRtQyAX{7mEmK3bTs<<S}6PGu;>~PoCiXs$SF6+lcnsa@aMYQ&Peczslrm7N^4j$<MbSFYi5CK)WTc=?rq}m>xz%<WR7)"
        b"B9zcd~fvp$Lq6VmT&|=ARaU@6U?B>rWMdWokLK<nI)L<>Z-6qF|)={ohjr<_9njSeP?|foc!-=Hm5D0uQEyau99W*t10+uet$ugVE0v&"
        b"eKprA!jF(LMG)ooJU?~IP85fPWS7kl+gQ6Q9?y36vuo@3B?acQ}`z+p}Ue~r6(h|;}wJp6+{;j5MgOS2bF7KN+=f=B-{Rs63R!B4-Enf"
        b"5$=$D8+VT>p?WZ;gxZmr61v}&5cyY8LRaN586}j?h>&F9k(^ON8Q&}CNR&|YqlFT>DkXIPTPUH%uRN!O-hYV_%ADxGg%Y~n92DZmD52Z"
        b"tVHQLQ#R1Uc`z1;!EfBN`EblDx{LU+U*(9j%OuEjP2^FBhSmBby#ZY%SnVLPXlbLf=i@~+0Cm6&MV5tlj6m(g;m2UGQP$KT&p6EK<WU7"
        b"}tkSgHhMXSC%8piHY`Kc$e;|u6g+d&r=%D9R}I#tG9e_a_@+r@v2GA=Q3my>I~eMTQqg-eFkCPl02(=GXM3FoXQ*zk7y4so`oZZUUWc^"
        b";7i74<SQz*-HVoo%df$osDP+-0!cy)GRpAaR6B+dM$BZ9`D8d8irTDz0PK(V7FNj^*Yeu(GIe2sLJ}SxIaD+~ai_;U2wSmgh3V<K!AfO"
        b"1{W*yv&p8vMAW~9hD;*!8dM^hPr92i|z@_dx>yvocLdd)Vs)3_k@AtNj?mJjrN4{Eva|n+j7J{clBVrC+I(9PuSj-V1}CJ<DQVh>7Ees"
        b"`JS+dU^iV|;<KW^2L2^^{7+W&y4p*+sVn+8rp94{cazCioPj%}O&}$PY<E2#m0Nkr&cHE2mLhdD`3>s7aP&>y24&5e8}Ej9n=-cSk&8n"
        b"eY_biO@TWs?6l2q2<gIz=E$PbOH4Y(R6<6GrpgtkkYVxTf<Z28@R9i4#rU*2rRKP1$qfF2|&Q*3D5w$@=+4q8&F#W8&YUKU=GD}_KIbc"
        b"YqvQ4BpqRsgRNac{a%N!<3V*@nr?;du?M;Le#mBHOrxNNB4-Y!ztO5m3vn^_7)@n!#=N2TgW>cVofRA%e=ODac%N6qQdKqWXiWT??Gy0"
        b"BcVr%KRdvL-JLjGm$as^~CahqHtRphuH_=sS)7jRcc;5^yOfieJaRipscF)~emlW<uOwEpXZ~e0n8M)AMxE^A0%+8SFxu6$p_CZS2zjf"
        b"$TA@OukDOQ6VNHlox7v@RFNQbf?5zN}tz~WNI~(=I_31S5NYI3X6#tG0{38lGE}Y4G=jRrD{|nn)n^X(^=?K0)UAjkfI+{lAIZJoLmcb"
        b"ToPqM#4uHd07&&yWj^+zhOqG+k)4Wa200;wev^AK1m2uorZsl#(K3u9HugmDl>qMx#z{6o$@-z>2%sie;Su;q-h22_-W-LkY(UB0mR%L"
        b"~Zv}sKNh8NqHUxn_E)v)<pAA<*VQ40}=pak{ZIQki=aQnz)xm`(OYmNn=^n4bH-f@9klFYN;zmc507hQ$DeC5f(<IbLGYg?=#o8TEY3n"
        b"*e*2{VnYTaz^0+7ITAI5rH{r<gth=~hYN3Gne!pLazLzwu!exvnw`-b)R+x{-4h4NUw-QVvwR+f^=;R?>rqR0mnfNmDuELHO2-Co=ndV"
        b"19&<ojloC*^J?twb4jb5UsziV~@2^KEUpn`Kv^VT=MmD~3IAJr?ZEWF5O;?9D{@+V@6njek2j&S!{@GN<HCw{J`Vdot}yBST1EtT#>sc"
        b"*>4m`TdZj_*A0jj)+2|>~C|)Y_9`FO&*^*b7|{lxv`9wxi`3rMg|l!Ozg<C>ehkXKlLMviHp0D)T3?xrz6taU8g=)IcZU=j9Myir}ACk"
        b"YSm3?&Qp^q<vC-Kc!jmx?~(A!BZ1>d8V&phj|f9QZxvOWr4oysu|&dbLl;7BKURK3>2bIbWm}hCQ;U=h2+w{XDOh0laZNV!QJU(2aVJf"
        b"oF~%xw_xP3yCZa@C*3lXHjj}Fii|-HSN1um@zvIK-@nIVu9wU!u1F3`_ekfhX-(lsyJ*<?F1%2fjrXWbUZyzgyls?yG>LzpvX$#UWq~!"
        b"@?H)}Uno0q7;pxeozo9mQG6~?UuR)xXm;-Ly-Tmn>KCe(MiQy`~jg;Qx_&m=M?wNWY<1}Tug@r-xg9lSx`HlfhusJQFg(S9iHJ%S{FAV"
        b"u#`(Ob$MTxGyESvEr2CHXtNOF|kA^Lf;xWp40BY@`Co2wC=C8h|rX4$zr3hNRRFrYQA;X>gotls@>KZW2(QL^A?46$K4mEU98@v}~-l{"
        b"AM}9p41<(lt_4#EI=Zij!QIftNF%hTjz}mfg_ZEs0<xUR#eO0gH~56O*k>TbQ*<VDzQUt4Kl-B${thoNi3svITU4&ZVFX&n1Y3A8XDja"
        b"Y0v2txXId8zFwyRCP9tWWwb93TrdsR7Brp^t35QNxzR3(krJTNu_1kv1dE><8q(o=Trg%Y4I>4=-0da0_wDv>eu3}4ma45XW)^~|`395"
        b"FnEOV)H<DtXB{pqEy;(6dsgb4q6_%*91yBIX`X+i)au>k52^31auMlOSXp5Gb5p{5lT1)Uub5sJ~4NX^AqDp}NHdF8GG7#sFs?yati3f"
        b"6d$lQq9HPZd7ra}pIvBik`!7t5(oMka#9-oBiWu0T)mO)5<%JP%#qf7yw_l?yDt%Dh$LK^Q`mO)dGzEXx=;^5IMO5=fGFjEPC49&uv2a"
        b"HGL9n?td)&8l6cf@-+$~%qO_wo$OfRlGKOOZ1MD@l7HM`{AM%XhifM8G=hC+j*{rY6N7lu;4IrL(SlgM29Y`-Hu%)sP^~ff?AU9D-GGD"
        b"Prm`(vGP3ciP7$;uZ;-s>dI|CIUB62D}CG-hZ=UEnNFKoA0ue1rR`?_v0SJ>Lwc9``&+0AUKS<-3>DU4B^OInM{+~!%_Gj%Pjz@_-24f"
        b"?VF#jn(K!%&2hEB>eJXjZ!C^eIwE(<$6VdMCFtM=fn^EM$BPQRZ*%dv3jBc;O!WSFu#Tlj790O@RvvL+r$T{t5C|p!vKzdW**t=6m@49"
        b"i&X8W`kB8=L@;tj>TOmHQZBJ=3RdMa@2lTR72Da<DGXKDP?&f%Skzbuu_kK}B%(CFl0jOP!h7BP!w@Xu}ua!&ebXHQD228M`l?m`TF&~"
        b"aKvC${g&LFz_LN#&t916V#mPeuvIP+k>lto^WS4~{qRx5=@MmJ+w$U4%Vq?x>B+?!_c8_7xqB#^oj^+9;=f2=CMQx>%=LHw*xra62-Qe"
        b"}@eB@qYSrAH0|9Y3Lx;mhm@+R2tT@<4J6oVe?W`_r!Yp!=d`&ygX<roM8>?*+Fhk;seSz6tL$dMDrJcW&bRTQvck1!gVRDre(>O4=PvM"
        b"jS))<oHK9i)jNV1Q#lE%%~m!WMQ=x!pim(6pNKa03uFu7g;^aFb`c@#~}a$eQl)PBZOiJEyI)?*cIwAO18sGFn70(?@}B@3s?_z=dGIB"
        b"D;I;N!w`MVR>W-{L&614rJKe&oNM({g?#2AtG1J=UOr#$P4N@=e3jcwd*M*)$EODIb?oq55nCbU14LR|Fl}yUqfaJHtr4X#S_@xxZYm<"
        b"n!n9Zbc9jKt^I-sCJeWADP#6{5X9CdJ_rjvejK$<;<8%>ODKGZ_HfE85=8U`c&pElyY_x1qi;z*upi6?0r>U<I;$4L8Nll*;cTV+tD8W"
        b"9Yv^0jr^OL&DOok25dL<u79P7q2iO9OVDzr2?w19@yDg}Hb8q0AC^;WVdfPOy;vW81pWt)pEyqD$nB(>%2NK@-F^^<7^Rls%{9@Wo>n&"
        b"9yk+EbR*k8S0OcbZEQ#CdA#wc2`q)4;vY@qy~lb%wx(sEDx@n32E==bKfMtP;f%4CJRdPO*{llJ#@$sYn&aQJIS<QXw53*rbzM=i+i5="
        b"Gb5Xv0JkWB<;S)H~c*KcCvk3GofBm*YPs^blNg8#hPI&bSbz`WRb7UAIi=Q;Q%*thCOhc=jIQC5pD)Z;9U&!hc{Fp?(6)C729L;XI~mj"
        b"iOnCzR|QMx{rtJr6BMnCZ{?)FaXeM$k8sFRI+TP^=JxZa{<fb#bil?8mgmp<tzzzhNyPl&*%Mk`TAV_?l{|l%?@Lp_=1-I{rO41!=a1z"
        b"3&lbg9lg=7~q*)f}$Qp8U^pMe$lEK~vzMSHp1ilh`0{)4$YhO+<=c|DipWC_bX6gRJuJ*F=A;rh=Pw+-Z=vUrGxqgR&nDlx(Ha1zSyUY"
        b"Nz>P^F=cBn!LY<pKFu&5(ii!qd*j+{hkUNiTHUwu^$TkPaQIg#b{@onlv7LYm8Hz4GVTEgc+kv4pLTa+KgP?HlzVJM~u)py_oCEa_XZa"
        b"x!`KpD1Gc#m<$6^hxY(si?yhTgR}bW-m?VQ3siYvR6Wql0nQ7@qrKLPjhjj&@<h9a~1Mt3dZe^IYYBzRhLw<YdRTQD%!s<SORbBC^y?n"
        b"DSih=u@k-5{57j!z6ae>98B#7RSKB?%9#hn3COU2Zxe*p5`Tp4<`ZeL-?y<TaIVJu2KWVK74O5fvtVG%Au^vT>jKP{Qk^7eEli=@Vm9l"
        b"8VLSV`|vwxGY*1(-~T=K;Z1Hq5PT;bu)?x}_S5(6VL#oZx<_|{DJBVBYNkbOC;?(3!0}EHnhz5po$aS}D(HSHU;e47K;<i(AfLlG^uwF"
        b"|^tS)#etI5{ep}D>({J0;{gjc?C;O@1N}hqu_kVal_2;PAp2wW(J6W*j*ho=)YnU+DMr{fVRFPb2s=;G;4$9<9JdWXWSmqoGg~678slh"
        b"OUh^F0j&W;;mvdV@#mSSdR?CA?9AtpMZ9UmTtdqo9jDIq{A%sM{ev*^SitmBh|kNADZr@Rx~JFeqXPB65!-rDi`AC%JC%|=>rAMa%PrU"
        b"(Y@p;r5iezpoK_uz)9((4h%kSG`CZe^rFLAw{kmlG=pB~O@Q=fMPT=`xeN2?HvIvB6E#PmVg0`q@Zo9@84x`QkFC!D%%#z3y^fSSz-RQ"
        b"%equ0MewhH|@I_->nTItI|F;hf2s69w=mOy-KYsJ#IGJMx#b3W<tc8YEp?z2_opSiDivYa;#h%k%yyBHa|6@Xq5GqTNuILIPT^N;6}g?"
        b"AN2!K0SS?teb8`Ef)$Q!10$$_MF3*oH8A$o>H+Lq7#|xLoHhrMOid51yx7tOCXNlMiJ`<8)s%#=B^@^nekqa$Mhwrpar<7|(qKvY&K#O"
        b"xJ^IlPZ8#2ZGC8QcFV-Vw>=ftTCMmYEs5HIwzM&7*q~n>Jwo<TS8BU*(JCYu6+EMBzhn#%bPIK~`Y6aWA7Hdxaz8*WRKbDhsQHhq?F-M"
        b"IcbexpOanNR*B<0lzQa))(ITv@6Vc5O`v(NXtZGCds#&=nO{dBjXz{cq-lMQX{La4TJ7l}JaGzk%^MT%t716%Ta)jj>lmRy*M&8kYFWl"
        b"Kuqbrs}l<wa)h1v22s1!eE=5ICWxmYmQZw{I*k^bnL8QdW79No0i&K^fgw?)H<}PB`)+VZ<XSe;1Uoj%McJ@$Q8;5N-M>sG&_RXg~GBY"
        b"v6xK5XTKVYOTEZ0@*O4w#?j%A#&S|Qo;E-qw0OXfy0tVOQ019!Ue=6m)LFxJU9h!W8`lObwp2Oth|3^X-T)f>khiY^eZLylTO7Mx0$1l"
        b"Diz7b%m0^HQw$$^%&96x?EmCdKeD*X4smlX3}3xjGA}VNHC@PKR%YFE4*4hS@kb_od%G$7p~jn2sad=o2sA~gw3AE%#;!)Y%62Wk{SJT"
        b"o9sc$^{5$;)PnVPDi-}qYsG9TSRui`>Y>me{G*oKOE)FM>f~LR*<+Z0~t)fsM>FYtGcvFqyy_!L=m~c}YyTkiRa-;iqYGWVIYGd0^)y6"
        b")mE{4}Aep(xolZTMMXcXV?|DM{I5|1CP&i#76H7ol6)z$oD0<7&6&|(p-ET4_*f6#)MV%-~}-Ad!q{<~_~l^FtlKbR)Dui^y~L~-l7n`"
        b"vd>-r-HUhq?$kL(DK*lK?vow>IP~u1OdjLDo*LPz@A151e^}V*qAO5}n8h0f=0AO(fWc0h;FiGovI|v-Uxy7hBPLFuLZ`TAPx9t;qA+m"
        b"nt#KQcp?JC2BXT)YGa}Lam83Z8xNlB8`ID*NL?NE4%FIFF$L$wHW#zYP-GAiU5n$R_f_s4<LX((aoW1279T-F4d$c={qHzre=Arlp-|1"
        b"Cra5#BZ{O3^~OR7s+B-wAt?Pt`AHfY{G+M%{ex(%Ne!7$uBr+u=qLQH{BT(vNnG6ZTbnQxm9Q8vj~#0McYOLgKK&h^{_TF;6kH4%sW#<"
        b"pl}6ctfe-{>*P%^{e7~L8icG8JQ`AJiN)=MfK*|X#d+X*)2gX9>%EGc8-sTOQD+>VZzo^8w5dBbD__k_;<)kzq!I<<)&|h|y1+)<vkA>"
        b"<o4{ZB7YmDL@G$34Mfes#UaHn5hRcIbus6_o;tM)q7;z3>Yf1i2Nvt1rquBxKe7%n;Ccq3(Qje*d%RLa`EoLbS{Oio7pH@5Yk+2zH51D"
        b"Bu=*Zentya&F!`fofM2yM&3f8$F-x<Pr$7)efzvl(aqU1ziBVYtj;VN5yk_)Z|qp9?5j$LzO`;=fo&5!$o|c>f*Ns;fGHE>9gmx1V(Yt"
        b"v}joeM@8`8vT{q&5Ny3N=&0aJ8@#K(SH}`f)kB?rEEQF^zTOfXf^snOBb&i{W>|t)FYm0^k+f9Hn@0b^oKU`fJT4FZP(Uo^wU)Pwtm~b"
        b"?TT+L$>_Z@`{=>lKI*E?o=1#4RK}ZI#Q~5UC8d;vSXi-~XH4DX*V8;hj4&&Ch=27N3-B)bdVlPd1&H6{7NM51wGP0#Llw3K9=Nm!_kU_"
        b"3_}@9@c^S>sOZ>2wJzEi0vnmncU;YP{h)r9Bo)*O|LfLtT!Lx7xh{cxwp{%z%qlyIX`noHmO8Vd>KVX#pbxP%rKUYao{#-DvpoE=9)=k"
        b"hCRb-rLe?(w;q1#2M1nM3UCAt%Bh8Qb<t7=vD)a+(pDG#L&bBcgE5a|9NtNuk<*2gEr|NTE9{(t-!@n7JXaKTZ12Y`2aPB^9^wcs6knT"
        b"eVP<oAG*x0wtd%C{s(@)Cjc4&g{hAvOaIk}5BP73-#9P)dTvpmdD`L03vRG(}><j8hBac#fOp^kLnOxLI>n5}AQ*v+P7n`1Z4Cf-?}~N"
        b"iDl$M7@Km!)pse4Z!hNCWuj@06%p87Dk8it|S4ybLJg0u|bdca7bZS9l(4{lv?hnr7%&78=>ILq<ADsNxqUWnxO46uqb>s0R|W>PGb~!"
        b"^?{BYd8=gXG3CMH-9D>2xQNwMDjQNuJ;k}<wf-TTV#|HLVoz*Tluu02ak;3D>}HC-svMEpDe=egn4Oc-kEkebzA*e$MHxQ;sQ-_vC@c6"
        b"_RFrW$#Dx%sii;F}L`8X*I*we6C}xT=By1s{swneO<U@lrU?lpGZ{zN<in1O|6f^b6qL}%itfIe4MR~bf%>}A0+(g<rX1hO8QC>duT3A"
        b"IHv<rdmm-hs^&o-EUxr%b*eDbKGyzjrFqP(p&cKj<<l!Z=un1{DUiEfc5m{DF>E<pyRV6rw^ghwk5!?-BPYRS4|aBe|F*Ti!-m<kyiCP"
        b"8q#`~eRBzO+O&u}o%-r6|7MwUiSm>W2^BV)C~4wbD;mMvco6M8Taa0;L?btbVK{_@PvlTD~MS9+xk<$P<rBf_L!h=)|RZ3FCD(c8j7UN"
        b"R>;jy6K4ss_#vtR|(Pdf&4?OmtILQcu%#eBuJgi<gmXz1Jf^J<)9Qn{Z5)kQF0jEZDr$wDlkKOhXXsV^ZtNx7zpw-C-cngL!;3qUF*}p"
        b";?+TEO_5#9Wg~5zh5A7XC+ar2ZOUrPz&>`wjaG54>d_+i;v$q<K~u^QlN^e@cN9%j);_Ye0eb^iYT8?zt96vGReN}iEn=o97&Y4L(=vW"
        b"%>Y*wmSk5>j-%B1=oOmPchrW_A7jVPzY{kBQ2)1ilR@?Q!_N%CnH{M88ChFr+fI`0&Cm>6gDoNy)RZ1rM>8QRXuOHt5s*};Y_FhnhV&t"
        b"5$j9iH>6tw5*ld421I9kuZ7ou&?7E@BdHT8L{x$H4Q4}lAIvQ=*)!>*5*<kHKel~451vi;}ag?+CU%(Q|q34vMwt_XW#VC@X6Ge;X;H="
        b"DfY6U*u!0eb&Nc>nhh-smpgs$(p=jAT4?9YnA3$^sU_e6Yx?;o!)MW=CH_iSnQ7Nwz<!-~TT!)o<&0sa_=`mTKyZf;<<1nV_{j5S}*(y"
        b";~ig1p{upJ-@Qim?LQI??T?c|0jg!`_B`emv`sgLgeRf!X$18TKj)UcwSEl&)d%vp7mBTL2LUZ!n1WxD!~zLlm~(%KdVhuc$g`fgOnal"
        b"KwMl3aJIZnNsJL#S+dX1L0tE0=Vy(EUSuN}#3cy!S}42k4hOQrbB#g4=~yUp<S>A^ICYN4LK*d<a}xQ+6ptXTn7y>)_d#6sSA`E(A$t8"
        b"tE$L{!%M8w49xN_J!RIS@_gp8WU1AJJ6N#MV>2j@&N&tWrX11*59ab=cUc)m{oC>rcuXqlfadW_=O+6%F-nIfCur%gv@Rd9@Z`<q}jgZ"
        b"@I_2z9TdGb>I%)D)tSWx}XS_LVUhl7b5%!MC&eVg@#o}0Jbu}k0o7W204=giyct^35hZTltjHffq1w!VFHamsE^Rxy2EgE@DylGm&C;T"
        b"LH&ynoa-!|hK^Lzh3f*ny{0N!ePn5KerxFuAK$?ax@4?7w1RBDI%S-}zXq={f`xzXG153*N8za|@Hz`T_$K+acX0V_j_2*}}xqprQT)1"
        b"(|9+{a0C-sH>M)m@H;tvi!vsCR^23{>v>)EIw~4AJxMWW(K0$ay#RhFSn|>r+OW}e_nN4Zb-J*|3tTC{dwJ%n=78)B<?Dq%|W+i`44ql"
        b"-cNN~-hW=V1-DXkTi$<Bw`KKKqnz|1)_2eVO8~K4VX0c2=(xwWFN$r4ucyrT?a(Q_TbXs!LhC1;!jEU2!tJLZ10POs!eQH=_76X*6RKj"
        b"{-|zn($iRz%rX9B39+w)pzOI`$r8fKzBvJ8%PVhe{BELdsTbAs9!q8RlKdSVO=-BW-3NK3s{LkLvf6x?Y@juqC_pN$g%DrpR0V;pvFx0"
        b"6x4wDtjTrGj1o!PCrva%+rC-ODM$+?^>JVBxwT8%~AR+<}RzZ^1i@=cds4EN}A=UDzfrP@s?pRay&t5Z_CTVKS95_HjuX#zFKT5_+-1a"
        b"tx;mE3(KNkGvougMm>s^2r_=o<wBLuehK%Rpzq%6+fXnE@EFWY$6usQEY|H-2ZdP{A&=X9Z9P4PlUG<PffU(*`h6S%<zye77{xuB>@_@"
        b"UPBxTeL93$_S0J{;k$WR6Gz=TNDyedKbtEA4zyFgc@mzAcy){EBzK^e)p61TcK&1>zJR&+N7WLWha?Q?<A6G;sNC>LZ~i6<u|xk0!^cZ"
        b"U{ZpMgVSTx@(AgFchOZ1ox#xxd0JQm*x)I9(8bz3?g7R@v3t~ykhxn1P1bfG+I@*Z0T~^gt?`41ENK^5>M~U;2fWckb(4o1s&!G?pR`8"
        b"g3w5@o@1XBUt0%E)Q+5D_0N(6C#Wt!fW`CVk3xJHw-L-nr_p(Gw%U7k<v8hv%&poL=dA5j*>we&}A~gnb*IRPwIzr0w#_+4XA@LmHj0h"
        b"|!OYw$?5;4J#k(a*6g2Rodpi0j&^afOwu_9oSlrM|=ma0Ovs3R%^?W>ilBvIv3qJ-(@0WG?px7DOJQ)K5D7O^UWLBDk+D|@}LXp9=J*w"
        b"JkjPEFP1i7+#jmcm_izm&v}Z;pE7LvW8V#<63KU$-9V0jJAMJ!Y+vS<L*_g@IML5S+)RClFJ|IDs*7g%BpSQdt$f3@X8>dW^FXK=V$7b"
        b"=uwzy*{F~v#K^(R()-frHEN=9u(~-RZ;3#B^IFJ+bq=lGwtc6Ri9>R`Y`-eg2?AUc@gE^#P(T5{yfV40GLOo!tpbCZIZeVOX_XDT+~f^"
        b">e<o8M>EH9NmZQ2?<PLX21QWZCC4Urd+*k+h|J@-SbIj8XpvWsOX{6?0yKTbvc}Cb>RZiz!3@}qi+t>f(w!s41>6i-+-xSIFH!Fag<NH"
        b"%Pv^k;#q4vZ+B7<$(K>p++z&jQr{!?ohy_P2oEZ!tEn70Xj#|z<+mf`Ay-OWLg4N;sF><m7vMlp&5GV-JJjPGGfIdcR!XypqtUr0ux|R"
        b"*d@3N#=JrLjU{tMmc*ocs`D8EParFrm>T({jW#$Sm|k9e0VkMq)%9acNI9U_GQqz2~>I7{20xzlquHt;JLQbzef?Cr5LjAU8=<mmp4Oz"
        b">d<VE7PHuG~{!P1P*#yQ*38Lgo876N5ogkM>xorP08!CrTu^>jrT!P6Or+!9Vul^d^%naq;jnLz&TPCW<gYpW7Z!MVK5~-Jt=W)K<3@5"
        b"q2l=t>JFDc^Sf*cWrQMFH2fkGRi{jF=?<*FlBc6@uYEJiROUXhU;c=*=iO%i?3T!bUraxuj!a^nNIpxM+R1$CLwG;;9@95NvU^BM^gfI"
        b"V6hT!^t{dtwy<Xlz_I*h?+73?287uMqsD5}__0*;+(F%`5(FL@YSXtZ&N*r*y~Cme^MF}n#zU-d%#M-c)07Qpms|TAKtg-*$sj<-wGXr"
        b"5Z?Evi!iiy*S5)q`%c$8)*<Cfj4J}CN3*BV)`l>+FW&2bb_O>?Cu)#fi=Et$U#<HC%yRy3iuMn=u$!<j?z;8UDfA;pO7~fHdk3F$U7XP"
        b"t+Y*mEs;08o{6bH;VbUM%!IFkzIGT<j}KvdU+;?|G50jZH1>jA5oB)aT7^njP9Hmdqaf-^lxzpEbbT_1WDg+qfIc|Bm!81CSdS%1|AU+"
        b"mBf&|+L_^nm3gNL&$u5>5|T#DV~kg|x5g0c!)4L51x8NT9-XdsYQUS>4_XDtD%!LIvYFLGfpPckiv^oj11=04w`b1_05(c`d79)bgIQ9"
        b"_c@q7^0{QRvt2vCGlc~-uWCL;60x*d~Ygkk8H8%mXQ_v20L2IkHn<?Mxa4pg47wEDLEy|AJpAQjWN@xG*?BdTiKa#O_|B8<SU8gsaGD_"
        b"bJ@S6=--t+L3ujQRZP;+%Bl|a?%Pl|2?<|-%V+(5YePBdkERWETU%UrsBNg^ltrUZX3&O`GpOA;t7PxmhH~Xow4t<a%o&L2mYUv5sBI{"
        b"RqaJ3fAY->y?mf4m^kAJrtfkZnlsjzhGW-&oHWW?op!N;E4VCl@a#F4hwe2AJaT`jO3QFc!TJ=<ro7+%K{>3jvFUZYpsA^qnZKxaU0~I"
        b"W<yaX+X()tDMIjM=dHdIE@J_$77v<>x0Z{iftiXh91Nd!eZ?$j`7SawAsJrfG?zyNKIr^j+8FPw9_PI*qf*CaaoHq*AbcRxc%XgfEr-h"
        b"ta^Sf(g(OuZ+5TE<5bsXO>YRPfKe@dWq%DU1({szatxl~l?~_Kj|<=&1-8QDZIKP}Nf*;DCUT*UjM*xtu(7-DNZ!o|KMFgJE-kgDbBwN"
        b"lYbcC)XuxK4F%A&&Z|$yUJ{EAWhY8+Q!<0k9|c)zKWbaN5?@q9#YBa7&%v&3lIAb32&Z&+8MWNZCE~it~4X@EEm9-(|J0WeT<M`^y=;8"
        b"XdGF+eePk>-l+KJIPk=#kSBH$4p;IwKlW;Oex1zk{123o)d}m0#a<e7gc18#6@=a5m6%br$Y#w%AjK;MNxxgX5^=9kI^)#I8gn>o&cgi"
        b"q4qoYFtw1StKoGo=D!a7WpC9sBF)`o@Rr&Y(X=CmIuOyh~hsIoRva0dWn9Ka0R{DMjuXNIw({5|c;e`oO;?&LD-ORu8!3k4&-4!wXgt+"
        b"zF?BGYu4kU$;hIbp-c(Y8PT#lkLybMcRBbd1bt|COGls*kN&v#)?@(lbCQsXNH+<)S=KfQMtz4J=nWT^4ST|P>DM=p^4xq*qf(5E=V`9"
        b"xIa|G~HECq!k+$<TqfkNt;4Wj>a3QJMd@{gSB6eR~v@!TO!#M&1?5{eiyD4~WX#_y3xxjPn5gt3(eUaMD`h7Jy@;;qj^}9}3#oZrBZOH"
        b"Pt207=G>DkGl;p#E!jS@KG{ilEUme(qNMMx`|R6k2@`P(vm<d7|#9K@91Wl1jIsd#nS+xf;VZUp^*EIM$Zl7uI_{p)83CeIeHYEXE*ME"
        b"=8dou_2Vvj$|x22yqMAQFz#NWnvjvXZB&*jUpS4w&3vV*ct4Lnzq!fy+m|~2Qap@5IU;57-5i>(aEm0|faH5!clV>*_)6xYXqa>=9G5s"
        b"mYM;T7>{`c3WwMLul9cP0o0>>SzHHI&t|1I}RN2lp$(AlnR@wy&jHpnG2OxzxI2}P@yX{euWTjwjUIRfIC=6^EK=XbP6t?|5D6F0!p94"
        b"w0(eP_QVe5Yg3cH<x!frng3d5}wP}uDkL17PC;use1dqw8C9&<<98)Gevv4o@0kkkwV4vs2rlB+r^U)R)M`ee=*S%Qo-&X;+ZtTCq^7d"
        b")ZkY>m_}N>JH%H3MH(C~Hu)DU5Bgln-21WU|`O%^MykEwac=OQb=hw3%sW>a0M)G3%C1bLgameoWU}|J|35<DUdWO0tB7pw_2}sXUi1N"
        b">-FZa*06Sk0{?s4_nyKu|!?8?lOxAmF2x!A~@n_5)CgbL5}#jLVO@#SoWfWBEcFTB<K^06RlFI!au%`KSr4o*dPfw0^>-cG^<pBO*l<>"
        b"C(mwH1N+J)9WLq!duziCmm^Mtm@vrdAKwsMlq_O^HMssbWpH^GXN5F~#L0C^@vuBo>7-<FV{I_gljA|Q@JL&|MG77JtrIwb$4*SMyo4R"
        b"bUY>^fQHA)v@dO0<3OqXdP5j~x1s7~s(hnsz;bo{}na}pBz6V+HT5}M9jqP`a_~G+O2l)g-Jzu&&+iDrCx>?Yp{o;rXE4)IlW8fJvL<6"
        b"aKDH<&+{C}S1D4EKX=Bh}uY>t^wB8<@#CM9Rjl&Q=fnML!pkL*H@{n+vmit>{}Sq$1ikdQGbn8KxQC9>!*W4oK3YAyVhSokfm@LOWxZ<"
        b"Sa$Z6&Mfx+o$UxWp^Mi(uxC_*Grb+!{_bPG3ARYS#UXZojF9>!zKOpP}2Y4xI8S-F~mR>|aN>S5Nlu)9p2hTz{T!zy1>4UgQ4tzfHG4V"
        b"6#M&6=Hg(W(E~xND-N+Gd+<Up!DrT<+!hrVR61bvpDzGwWh7UQPrtM5Fdls&B%F-vdgWgHH{`K)#<LsP&Rb-m8is!6KIUUDpu=h1UTVx"
        b"n(ll}f%z`{ZG-sGP)=w~s`;lHV{TUSLdnI1k~cGTze8kM3tD$qyr3Dn*Miog$jGX0%s(tL!t6QGUj7l0k%jAB5E-G0Jw!&fpN4gzuCSf"
        b"d6)bs|x<b>vIe}CE%V5unLnfjv!~tpny5cXq!eB*-_R>L%TDwSb_#fj%e^%qtB1tW~fRHQxZgk7V2{CGQ0)jO}hmg|Osx5|U46O*8vc>"
        b"kI0VA=cw29arjB@mTaG%CPKXj9P!BZUtSv9B2lm=VPu}V>4g4B)EWCNbcY&A1s$E`_GJ_y&4$dpr|e68a+DH&XmYYS7y%@}=4Sr1mnh&"
        b"_WZSO%nNEy=`B!*nJvyRaE!RV=97RT;kg^s*bxT!kBkxoS5smOBR|Ku(W{qt|eenD)_Mm1>Aee{9OE9pkGL=ulE=U}B1f0?(J<N>T%Ix"
        b"dMGuq}@2*Y%Ex%kL{)V0s)RUdK~68NHIZvOPaw~ufe1&ex~u4o5St$m<~>Z+v18s)oBo@4(Tt6ENXQcyi0A?01?u(Z=42$G08*>g!AgT"
        b"50xYmj2uIni<Az}^8hhoHX5X(X9WdF7vGEqy=8zDtY8LiEoK3)iV(3&1<kGY+fkX6Z}co?4A&tK2O-PrR5m{nFLVlA53O|6eE3+31tcx"
        b"z4M<};^b}^#W9Vk{VfC=vt`o#D*48(v`y@5DbA9wKv(v`Y3w^vyb!oWvJylegKYqa8*TrwU^WJd3qsJ>;7}Vfasr6GD24d6Q+PNskQ%@"
        b"ypVXluOb2)sKdJ_9T9a9|Q^6>1$qE@qNAtH5Any5Lqd?D$3k2OZ-yF-f>$W#WKqZj0EwZdlK9G2tT<E8?9-UM@tahm8+#_EIo3=q=Vl7"
        b"8G&!Ukv%IuMVU8@C$+N|l|W5lec<Dxf^>zAdEmTXlY0mEWWP3PoGcaywJz{nj>cMevES7TnvUvlz40MYOlwaVXq%(OgF?^rMaFqLhVWE"
        b"#5&*h|W<lS#ydeKa4WGWQ>deRW(=wHi;x<$J3u1wO))E$WKp^J8IQ$4yntj=`c1Zk_M31ddcsNaOk!l?9M6CPsgF4*gw#1>WETzRDS*("
        b"DBhOZC7<%>jGDm*wATA!(7r#SPwVAyuj-m-hXkIdsXA?PxH@vjf`=pED*mS@u2lI{AX<-y0vz4?xlCIzC5da1U78O*%oK<)4picWD#b;"
        b"#RJwme%s9Vm4&)~jh=wOXfj~lHGB^yT7!)kJ3U5a7z$#o9g&8^P<0@PO-_KWJSw!7luz7F=E@88v`idb&GwCIwhe_39T+;HH$|LwRi&J"
        b"5Yg6zKbV|1O6@-J1Zk?`g+#~ynWDyN(W?I5_+%p)ccgecntiY`ye9#)00Bt@VhP|iafVX1iti=+ZyW*xrI25-4j3a7t)ELG`?P>QlllG"
        b"AMNnX3V{uP^6YUAgU5ZG1B|zlO~<A$WAUJ24K9FQPH&x7A6iABwRH5Ho$AZ2?n7V&hs#(YOzjt0V{E@zIMdHXBRlJB{b#Xl~0!kS*CDo"
        b"qpRY>wYsg>kV$!5D~TomcvQKTx&aMuqMgD%{uxp<VW1B8_=1=nCEWR+ing4%C)I6CTsqzzwTyjB~0aMdN*rPLz!cvc>u-g2RG||tx02v"
        b"X}W~1nbe}GbECDF?})NOzhQ&=>Wh!WWs~N<`{&C$g%4f{Z$|X+Vyq?}ZyKhU8#MQBGrxY&t{(bHK2BXyrH~J?b6}`#*W#Swugc0!1=>{"
        b"Y$poZ7ag%TuDv3~;@qv10w1;;Rlk@Vtsf8x5kcaZq%5qr*0U5f^wntioben%~*Zp#<o}uq=(7r`%AKSa%_gX*OEP=cENEqmc#RA{2jw2"
        b"6xXrB&R_>uHf8GMncAHr$g&6%{({?hk&K@5xq*Gm*%fHB=3!{v%tH!z-?yyrH>qH9k;+4bfqr{cs>5dzei>Mjb>+|c@$O2HfLZ<E+mpe"
        b"AkmI(K3i4w^%ibhLRxbx>8VUm-G6>kml)t?H}jazp7Yi&~_IDAr}RMvdFOajTH}AG5fb$6|qxruGM+s}*oM4hfjz!hp{W;z(8*`Ha_u{"
        b"M720uA)&XE=cApn}xHWEW{KFs~np}%1I9#s0j%zDk`<00yc}4F5aX;POEj&CS8oG_CN>|?WAcdjdkHk4YQk`T3IP&ZW8M@-dSn`kh!g<"
        b">5K+VI@5ICOaYLDTX8`^vZhA+SlH|aa&5Jb_2)sa1;Dao>55;YvMQg0lt{etu?V1K{AOYR#w5bW&o5uI^=?8nQ>^`xy2X}@z&wb_(In}"
        b"IXCh1!n#8`MzA}uH>8s9AWmifuc`A9;blSkS?LgbsBqO7#*>#|VZP^{>hZkcGv?C;9oTjsNMas-8SJA00VyOBYV_?=xpH2e!o`KX|b}}"
        b"cXQc4Bwa$n1uGbl+;WW)~!R*Gn{o`i*54^HUY=7C^3#Jp^x#BU~p_h^0h#8uZDAIpn36J{E~a}{MW#IZBumzR%LpYLrTJ`-}CR7rzxV;"
        b"0tApc2WPrG?IkqjssyJ4^<^m^sh&hC@`QCv%Bjz`f{fLy(I5E5O_3t}9<o${5z6Mek5EJAow`Yv*NTpC<lJaKH<C#9TJTJC^e48p3uH<"
        b"UZnv;Ro7>!hmd(Ex#00=s{-O!?&zLW)NDICZPpyK4NFZ7OC2%Cfz=zKwHu=+{GMK%ZFDi5lgQi3lvfufA8i_M+*QutU)L}7!01~8o6x_"
        b"Q=>DkBW%VyQ}Y~D1I2DcS(OAD<tDZ?L(FYt-9Ru4@vx8#f`<%;YHAmH1}X&xgQ~7@{n`l18iWAHu^G3zPdHx@KdQBxKz3dHw#`~R&pL0"
        b"dr+J;VmD%6}GC0?vwoGZfW`Y{9K1K3yRA&{vAa5w?AW@qJpp>QOUY@2weDrZ3a8s!Z`FSlDrkD>eUM!?G@REY1yD*!!n%xoZV$S&z%_i"
        b"P7CyoYqDz3C_PR;z37=@+qx$*}LPRFrkjy9#52E=aFWvAv^MYEjD)?jF834u_RNO)PqXbjs%<+fRXu0dgNGxb9vMHZ&B{ploA4?zOW5G"
        b"tka$DdElhZ(7c+~sC_3K<Awj7aTCcTM1>w+Dc!epZ1`%lcp@uEaBCz&<e(U$-AL6W2P=L(%FXb>XX3^_hJ!ZkexHepMil61xQzByL|W1"
        b"{Q5)3P%OTBQ+=K88b?V74CwDIgx-`x<J)V5TZ(=B{>=8fpM)7+~Z!0sZ93-Bju@4*7lzmW!-<wD9fk{@ckrtDr!$&&?-;ra!?V}0Wem="
        b"p$MuwJ>sV|$kG0v%2{eU(#OGB)rp+NWvqfa{M2{RWP<eFD_l@YoY!d(O)*N6ge{vIW4R@i%U#BbwjuXUV-~drTU#Yc?~BW+W1h8ee^NS"
        b"MswIYG(Hj(ha@PEj&!$9w*p**#N3O98HJp(SD;9Y0P3OtFW60Jx2WHToJ5D!FDy^F!SE2vxI@K{WeWUUt1Y{<o3HeYTdvvb|wcspzxtK"
        b"v947#-jE|%!T$>KqqyitpdJ_coWeV;r<!1T)`UPf4BTTS0x4wRs>iOe-N5j`n|2%*(5o`Q&)&-8Fl;5~Wq#pnGlI$s~E3L@PbaPx-Qz{"
        b"U)76L1=JD;%VKYbZw4l5?(`<|W^{ZW<swKe%p6KoE?JWv-hm)~ytf-Ky)Rpu&Tq0nK$&8?OsWVX`i_uA9;GUSs3BDbZs%xNdUZ1E!{=a"
        b"gFPyJqW+yLQ$&n6Er_3{Ecq*NW_`$6`|qzB0EGBR6Qwv%f}(c58HVX{Ep5+1mjHJEX!#hx+)zhUkl1|W1ScKPLekxNJ<FCL|KZYGf=i6"
        b"{M{wZ2Vr@QY0L>oqTEnne?#ZlS>TQ&A%NoZUeuzStkCKe(9)D!RW#}92QOl0&FVW3afsV^P}<uBnCS`{mKLJNc{B)RkOz$=DqQk7SGue"
        b"9N_}JaTkYzWN%igHy{f)&Uo(zq1?U*aLthf(-V}IVlz33?Gl3I{U<O1rs$*|?PW5#=amHexV|I*r&U)D8zPOWx@ZleV_U7b7i_ec&>c3"
        b"d85lWj|6|z~@N*(4wpsoP&B1Q!xuXh!e5Hc2(p9e4G@J1E^AP^cNogEohYobU*PN){vN!}Y9L(WighGC9SGMt!K<Pv`xC;Otqk4~}EZ*"
        b"jO=DUq2VSA$opohIQk-?&Y$G%AJIDzf2~-w$bm)=1gVuQSkjB{eGl8c2C$S%4E`7(g<TmlLGwor`BM`yMK_U^G?9SshSwZz#YRP0F2)N"
        b"N;zYrFTi|J0)Vul--x_=Et6$*RyF^-|7Uhh{nxLEneYkb<KG86c6_NEV*k%$K+1?IAWW?ASh=*RS)szRG$Y3I$_exY^}*|NjXC!L^!<!"
        b"$t?@J8XSL9V*wgD^f{&>GdN9?IaI__>z5>N@$F7Wza)rJ9|xcJOOgyS7^mO)CFP7JdP>Ob%R4iZO!-~C9+gibxlHj)YFcUBXvgdeJres"
        b"Wr9^348D67%&5Xv33rQVBZ)}lSeCAeXEjz`^U$GCEi{&Wq<ukYU@(gdp-{f{#7Ud@j@kLKAlbUM90jN%G5-qK<$)XZdW=0;CgwE)k(3r"
        b"2ck+-k1{~g4eQ3UfWz4;8Lf2=i;9vy~9nNjW3*Iv}R`wrCC8YlI{*?3}y>id0n({7Q?fEu#WS<4n8s0D@4rRj0Wr&wM(j!p*~VkQ*sNG"
        b"4vnQv|8vq<u3j0N#UX;T(sfm5H!Rh7p`o-&){6iLGK+6#;TEHQ_CpF;|Nq`gUyMJHuWkXeL%!lnAb(g&^SjxrmzKZ;sx-nkmV%LU<~s;"
        b"R@lg3Z50p4Z^c3gh%%&DaP&Q6MXLdyZ);8@9pQkf2(Bvf9n0a{;Kz{7aBXO#b|*^-8Yz91rS$vtUIwbl_^tKJ&UYkTH>BW8z+kZj+(PU"
        b"57Lp>>9y};N@^vR^~-MSnSR--t@OTH7yYn)*}DITei@)!UU%h~@Jm9e6>S;kQeen^_o&3g0Cmw~;;G(c1tC*te!fQ|^1~uQw*lKi73&@"
        b"|m%3CPjqiSrPDh;MgDCnt;4ced8m;uQZHXo!%K5y7$mT#g*LGA99K%2I9N>_(*DUgpB<J{fyo|y20!e3RD01f}e`rl?wx;~=HTpXjNVP"
        b"<=DJV}0jn3_>Zux!xYyn=E;{qJ;TNROi)bWAHkLH`dqT{pwypGR$tD;*BU4hD;>G*_3#|JV#`VAH>SbkN;=QEX*-x?|Zi#1XjYf;CLvX"
        b"D!3QPv-2SO1@sW=07%Ir9{Dj~LmQnuV$pycnZF_KA%<n;w4hL{d^v%ekxMQ-0QpkV^DD-TjZ%kMkl8P{VOH&6meA1yUo)IqgOGMpOPuN"
        b"$C5J)Gih@wzzgd>Fc*=wTt&(tzEqT6}5}SY8SWD+QnkEi?yj;tWE8L@7qlk)5OW_$7>h2PihzIe^k4Gq1YFXo>fB-Ee6W%C{q-2>zS6m"
        b"WSF{9sVN8+KsE=}JOaceQy6_Gc`KJFn{l38JFW=RH>$P5IZ8h4+=g<XY20CCKVk7GNRwmQWvj*|DL2G{GBcCb2!FOh$TScXFr|`tJFR3"
        b"wFyk+&WS#?_T0plb*9LQ$(E>pu_;13Ki@<!PVu4Wi+Vxl^MaGn2(%dXv?nasmrf<QXx2iMk^)2M9u*3`^x}mPQRo?<Xz<Hwq!A##mnCo"
        b"Zy7UD1!odl5Xq@htxSngh*klisEQ8&&##D}wr4>!^Y@Md7pNqECD;-nK2Ys^IrJY_NrJUI1R8DI0#2{j>7@DfL644yQ?Q)oWM<)AK*GN"
        b"4rj`HF+Bmdsi>f*6S~+;_;1#U!^Pxuw=o7QK=L=g<N+<V~s-MF(K{@~EQ?>iO2Vy$GaXIr;R>K40U1+e1_-kQ?q9kN^|Kr*wcZzs@wH!"
        b"ZrHNAf1}0ch*>Iyo2XFH~L~!9~@P948XIyq3J5{jLM;(0ngCYS`e@N8-Qn@1>6flZn^(MIKu_jw&`AxN@gLssfFZzZ%~4bQtj;y*%h>("
        b"pj4Y#0Q<pNn^1#JuDi96%m!~DiObKFYE{%~Iao;MB+l9?w9eZ52h?Jmh2))WP|8vrKDUtMvUOdvRH>F$23Kr9IBQpp^dD2IRZJF?Y7H="
        b"Ydro7ma0HcO5rXup78bj{<XGR1(Gp_SEO~3_ENyr;rZY0jfgxvvY3G^uKxSbfm*wZlEK$*UEtzGWg)q&P#rygLT$T!~^6Ohw&o<$igYh"
        b"6ed#iUpfhtwiarLU~06~fXnyI!uucbYzsMURC2<Cp3D}5qxfO=D1ltV8U{awdYj4FpC&~npFEw><#bG0+T3g}7~=m&A+;3!b?GDF<`h@"
        b"sX-iKge+XkyT+MV@UF#l_&y+gcl|ZUc*h#6X}GZQ%#Ut0`;TEbNL9JnfL)i1S!2ID?EcdY#xDa}KVzUxQ6rP@^0&Jd6%TGf?4V0zPXw*"
        b"veCsK|~f20g5@dr6`ib8~X03mP29qAYaU};zRG{-l9<=CD4zygyd`oyFhB6OlW`%p9i?YlrVMbG>tcd?dzl$(t9}5*+$K4=NO*v*uV}6"
        b"5_~^Jg5Q4~3I6GZ{5>T2zjZ_Q&K!?*#NSPv|8^6n!T`^kBv4Nj&L5RR*XJY>eL(krf<yw1p6_@q{q{8aOFWGnKH3J%Mq-;D7tIooU9Rm"
        b"fo)sO5gbmMu`@1S18EJ|$oWWcH>lTAIl3_AWcs-!gvH(MRuG?3|SJ(nB<qpiF5Qer4tN2Am=A~o+g)Gi~i7U;Csx<SUky#Z<B0O2Pl+y"
        b"f(8z$r3iPElT*!%Ub!QP)h;>%5Rpm?;3@*5}jT?y`|$?0p0y!Md4E0DER>}l!;M_o{H-Un&kGFe5OQ*|XomlFcaEY_(`M5ewC#5*kAeo"
        b"=jU|9SOoFFvOR$IDTDd;1U7x0h4(?d9jyw{a^)eS7&u^=+tFKBrSCmsob9o-*8|n$5NH5NJ?UgXWuKOqB!i0$$e>K&8jIZfg3fw8F(?I"
        b"T+Ob(_Cb~RbdQX^;e7LqLa&2{&wWhiS<l|xy10j>DB=?Lobi;|J3a-YLXXu(F?u0hB}o?QN8MLK<~UjGL_R9Jfb`+j=5snry<*UhyLWm"
        b"!|9oOLnC^fPuw>Jm<&g!O(BYSuWQT?O-ZU0dOHBZ*&Y~Jn#5K4KWb40DG`P?4`KVnjupVVs)qV0=w~-q0SG^33=GZgB3|mkv7+2{$#ML"
        b"im;xB1A3<pp`zU4(TJ?>pp1mcXLi{b;-rS1{*yp$yv*KHoIDtiSbX*GgZRonUEUlmTjjC#7ve3veX!8(5ukn<+$Q%38gx_C9;{6T0+HS"
        b"f`z-yn-MLs(}jFnBx*|`y~7I<hK{|>9T9@xIU|Daw?<&5}{p=3>$q%s4V{3MwpoEriH_`BEeyVvkf^ctMk$(dAK1E8!JeNUAbShKYym>"
        b"wjh$vF*rb%w&^r*g@H?|_{48&?=Hk?&X^z2F9eVYiQ62L6@66W5vXY~P#s%JBw>cH{r<OP%>bR_bGG>v?)77T3F1T&efd&8h|8k2Rxnc"
        b"^2^ulf;E0gRrZK5?q&9s&(cXFj0pb41tF6JSqS!hXYQ6Hu%xkfJByp_=btO$%&O3D!t+nrJy9`#xJl>D#X7v;Ux=wlpt>EtL!pf9|)Bm"
        b"Sp0ZvOQR%V%vC%s6p33PFPM2s;uaX9dYjwi4=j1wWz!;O9Y-ttQ(R5qP3qCoty^$pPlv9|q|RGZLL}WZe{?m?gZG%<t7#8uPd?aO(30f"
        b"LD^QSQk;iNH#H{Ds=}o1iM-kt`^Wov<M<P8Np}bTX%G$w5Ixy1l)ii#h$K5DvHmX7_rO7-Ai2Rti5V3!SI3aDSTWx)C+C=arM<pT6q&a"
        b"Ago2Kf?Tay98drLO)G#6-fY3Wmr{V4uELInlDbI?CWa%!2!PML_Uz|($L($xJ9y3}U2BD^+S*;I2A>i%_LrT3e9ItGo*CeqAi3-HvLq5"
        b"-eY)V2yiyd=`d)pP2l$*WPwa<pPg>8^e{D$sorpI9320s6D_n?0$AiH0&gA%^YBqN7s1vi#hTc2p}7uJHgSLsdY6)}0lb)^}HIit@3CV"
        b"iR~ma@^Qe1WkBDp|_krgHP~t<Z63TR*GC#f`(sHRssrYTh%K<0!OYgm4TLQQC4FkmkdK4Ta)1k0e{r#Yd+jHGPn(!TKNB;2zx=)G09Z9"
        b"vNKR->6|Z(JnDJSydaw=4avUus(a@@c{9-|A+Z6DsB%-%ffQ-+Y~lML_7`EC8kgF@eV+1Z$ZYeT5<!+>SwMbW%l;CQP?b6Nxac542Hp2"
        b"IPN<;k=E+?QE%go(7Mb}fz>zYe7EC61+HRk*v$h&U!8e=p(F6&mGT0{4<9kleqNVu#@1SQn9QJ>go~1XB5mVgo4-$#jl}KL|OK@9>GV9"
        b"%kx1>^VycY3zpwh5S;)uvimZCE7XPyEwj!7W6gcgrxct^rU*&>Eo)Ka*_0IC;9RK18oGJsV;uF}=bifZHdiZOWu_cdd3x?~(}$5Eo~P3"
        b"uO<!mfcOBWDG{yQqtK2z^(DNNOo&5QZ4*(wMH7s*vUpDx@!tX<rth@$!Hx@FBCTWUAIch|a5N_lerT)^tXk;3YNaE8qVJ;moP4{f%h(4"
        b"NH&F%^IAYV1wes7Xze?1pCUZy@|(XS(RDUnXclA;<T;-OI@oW`|XLp#@7`cQ3THqyH__<-mc=7P+ZEqZQWJFSV2uR7iUNmiNTQuqjSm7"
        b"@w)mRq1EQfWx5==a#<&U5m(FOirH;dh%TKeSIl(F?dw^i=ZEu<GuM+yhe{tUTwULuH(e~DDaYKf3$0$pC?6s1f_Sjm9Wg%}idnkZX+s#"
        b"}@dOqrc3|>+q)I9xF6?3W`<eZf&uq2O%;XD<+jUf<=Us7;;A_Y;t^+TODY<v2jN^eEE2nN*X<3(MsHOU!=7&o+h#0oFTU%`+X<~@a&SP"
        b"c9hH8H_TEjIpR=-rl$#d79(b(xRTsv1bouFuOJ$Nt+B{Iyz30ETwTD5BS4gYNBc5mVtAbFD1az`%G$?yxNwQ0WTu^S-1Q=2k$VFEc(UH"
        b"m~|Q}siPQG*v*!%?7hQ!&Qt^3BC|-&$U~*NN>+oYR6j&b4lb>SR;_kI+b02yO_?Qr_>WL)S%#Qs2Mb%4wV`Jxj!ijrpn?a8^MP6`?nRh"
        b">RYzH-!P-idz4$)Ui3=oJHa5N(d0Qw^d0Yim(*v7R(4qkc(v)Y1X9nX^K&b<PhI=Q#Ei8+O%XTzY;yMv8L3;M4*&!3vmWX<w+&rOt7!-"
        b"1^aLvq?5$_#zjFq-nc;h8I)pdU8t#tSnxO8>~D6vza7jWPy9e=p}cm{ejFvQbINy>c!oaRFm_tzf>%Hp6ySnBT8C&qb+=$izEYiTYrX3"
        b"wWw=DK$xzDH@2b{+9YHK;?scYou7~Kx;i$Bdtub?wQg{Q4`+g8Q(a=Kk#V$6$hbTQPsTzQC`clb$R7JxM0hbBXr=)C$m8eRSL!<@jVEU"
        b"qSno(ge2JEoJVH}kNryCbX_GLYv6pDvSK#7SC(y7Zub1k5VSP0uu)_QT*rD!y{Fveb!IZ9F?ndjWx%5~S2jr$|ZV(6wnOr~_%Y6qGoA{"
        b"^=kJC$buqgZ{z<!0x~8D7AfkfjOKBbS+p6ENR3%FH6=X8%-T#_fAV(`YPmQG}8+v{dkJg((gq|0YN>)|LoESMM_wn>dN8!vIFjx*x?<8"
        b";_j*GS-y6x6;A!(x^Lak>8j2y+hg83Uo6RpyB=%6&sz*ZI`;LeSWfYoavrl#}f^~4FYomG_<8Cu%jptVrt54q_D?jwh!2seJoh7gP>0="
        b"xs?}f$FSs<=5=Ih72n6H6CkYgT8>tnzR<QC6&uCh7*teHpwIsnc|i*Nzq8eR(rKi~R^$pmzZ$y9@8T0Sey+<?FWu^IB~2Gg#OpL`gu3E"
        b"YMA&l`2=xeDQ&p!H&t6vc``y7@6i%<6irbkvlWO#B2#5EjzQEzIy*p)PA=tjqm@5+_UV>p@eU_R&y$xNI0zb7}?^{LT|ClROg{;(Ak#z"
        b"Zz1)CwHL$usMMBYw#?2e8UB8eYmi5Q<*j;7hJsT#8&UWOQ_3AaFte#{!%y2}%*^iaX%kwoR{6+F8-cEv=z91Nx^vzyvK5-mH{vqsD7>2"
        b"TSO0|xyW37Dd!E2=H)z`DE2A2Uz^wWo>)&L+gCq1&jT+wxp#=Q}1lU$tU8Tesq>Htj58Pb`XYtn_kF(y1d>Plo*6%WfVUv!QeN(XBRf$"
        b"ma5z+t7@0lRY)7#>OEhccWRIB{)cOXqU(Al2Sp|Bv*Jt%|6ETwAWJOHpFZSNnuj+ASqytF_x<1Cb1;DdInMO;V|Rchh95!+J74&m+!kd"
        b"kh@7IWqF$aHA1`ztAXp^6!1r<5s=~gO}rM>%T;`O1dWI|r=#hlNk@y4dLJy#YTPI<OFfP75e(fzn<Pn>CvmNfg1~Umm?J>!k>BJ7uf7>"
        b"A^rZ7An(;Uwa8$)R334Y*^BLqW5eS8eX)s)F@YY_vc94?@P)2*1U0IsT4Z0%8Rms&-_{OioER{MBQ88Z>hM~8Wxal{#>!syVmazcpG~v"
        b"j250flQk$?&kf<u${FOwE7{BihN$x|>hSMtlbk5?I!KAUKA2?3(3N3$MYk|-^9El{6j!p=<qK?1?Kab1&(In*NKU6ghdlEt_&KV3bg@T"
        b"ZuyufklX^2keN@>Ba_hMdM`es8*Xy;xXA9|Y1LZjso*p`Au&x$J<F-kk~n2h-Ewi186Gvf!EkiS7rBotd|rN!IM(N<91y1?H4*pbG)f_"
        b"27?9laiH=MIBX*G}2{YtxXR0%_{>Op}?ghGQWg^(9K4E^Keu?Vet=VF>5M$I8twL4@WfgUTGE8hr@r?hqLL!@i3Ta24!c_ha)vOc{uJV"
        b"^22$zhqKtj;jfZK2$!>Nt1c=@s$lXc%1xF<IfDC6uO<j3(MZ$QI)qT<K}<~eK^e|P!(3Y9W`2E05KtD+-ypE6K`>QOEfD3G?I|TJanYj"
        b"eu|A^f7{Bi(wHTDfIT^7cb|;G1ngk`h5|JM0M@2M-d0tjxl3~p+CZ#(xMX~a)Y8tJ^x&v#{b@Z6-4byLCr5deWU<{{{VG`7#5e(s11^c"
        b"iXI~1N+eB;X2FpQQsTOni;G<C&Tml1iH(m}$R4kPf@Y4F%!pnSQRBOICf%Tep??7L+@?q@oSicjeneTq4pI|-9bEQh2V6Q|)RHFDH}`F"
        b"v7g6!ghw&R91MRFniK8Q^Aw%ha@mo$mZA2G`Yqmbw&r(at*<Ikj=7+o83EJ$o-bsCJfAlRbcGDkq(f+7=EO7|0|V$G-ZILRMiQe)p)_s"
        b"l-d*Esxa)3am08TG%$O`Vfr+7nG~y+QQYXNfyu4w1ri)|NgU?Geca1Se&G`EiBo9&zv=J)_x}(V?S||To)?>OMf>E)qO7j8cpfmG$k)_"
        b")b-gUieP6yO2Wl-H8XPw3Z5>HXy${kk({`a$fFyR6!uj^D8tW%R_{LGJBH^?4$#|~Vx<yL+H>bYM`M^2#M3aCB|^+f0_i#Ik-eSkW@A?"
        b"Kuvp1GG?*ry$7eS^m!(Q>Iz+OY)PM`juqCOE6ivmJu$kj!Y**I^l|fa<QT*#=45{@*Vu#!~HJ{|c5XvdX27tndW73KhP;joe*G@omZV_"
        b"WrDehlcUXAH%Gr26QijP;vF#<HyWNBGp@+Voz?bPJ&Is`~0J}*1hFp+_KX)-Otzn$CnU!d{%ythl8ddmM`DarYrT9+TKJ;Nx;ePMrdoh"
        b")VgP4))YRYc*pck2P{7fO6#bHa5SMTj?nLgMNt#0=+dqeAp;qn?Po&E1~Z=oAXqAWTCQc0fO2islDU?|5%MlfilkEWbJN%ecO-)7vri+"
        b"Fr1|f9z8IEd@H+uZ7B@;h%%4rLhg57HL0-{&o3DQyV#9os$|B*ML{sXtfs3HMX0XPj3p(fXXxs!@eTh*;%T91M2Mql({<sYI17dNtc8*"
        b"NjRXEKSgx&UIz0W0k!W7Qb1i!BA{Gz+iSUoeqFfLH~5dS2U_JBRc<w_k_C_EnR@~AyyT?7fE1OiT)EXa;^QHon^?UIPT+@3toTQ@GoUM"
        b"}a;sS*ufnIE7o1>)a_y&4622i0@OYVHqbQ1<N*FZ5C1&Lx*6oePAT>CLQD08#YazN~y)<-Jm5ETDQdKIYO(&*iL(*RCRJK~y3V*U$(a&"
        b"%n`u1Qce>=x4do;h)a>}Na2l!!W87K`}IjqjfXSY!W7{=^4^0WB71_YkONSz)0J=&`Q`Zrv_8W2wa2*%6m2>Y-vW!3adp9dARs;Fk<r>"
        b"h9tn(IAXrXjtZL;F=_Rmg!th_LH%n^UNBEs`!$O{e^?H?%OC8<6JQZf4IOSl-+C2hnTuaTb145^sZ1S=`61HcsU&sk61UasGb9@;nA6s"
        b"wf2$ArftcPHXwt+N#^NY793D4%+e4t){bGhpMCI_9tDJY_1j$o&yJ_j8k>|?KkjW^&5C5yImj89YvPSCKZ<tZfg}QjI1vS6>cdxdZ#>J"
        b"a&(<iD>w2%I&N}Ux$*nC4hRMPV5Cf-V3$g&;7>3L7V-l9pk8}}51zh*f?ZEhus7%T`{O9sn@g1q1)CHG%gM|S!e9~It6BY`DPL#yT5M3"
        b"TTN9j0AJfdrz+IJMH%aC(nd&smx60*`bxyfGb4^E}B|^s;dh-%$?YkRTmZJP`aJpsM`3=NWE|X0pE+TqWf84DfU}^|NZ|MfWZ{Zj$uTn"
        b"uqsWG#^e^GDX)QdYs7Ga4gKS~Lmhja?XgeRXV3Q_k~m8@8-8BSf%d1O+scXJ^jiWIL<l7N(R0Nt@{NoA*HZ1RT&7EZFB&B$}gkYX##h>"
        b"AP&#wnIbrs5oe<}xDiS@wmIbbq+)LkUe#ndQVL<B}zQ$ZzU6md<?1W@hy&t(>S?G}4U9K7#2k!CRlSR6aH;bk1@@?AV@g{T<)2nx2ynh"
        b"&l+ph)cR)rDARda8O|20|ZZ7nnT;t)70HWA?ZKlyROlI1{+73r-!SV2>n%cPc)04qgMW55eomb?0nuMa1nx?6f$n+$(5oSDb%GR^jHn#"
        b"CbPS!#YJsxu$<i^8dA|C>I~}OXlfqgvMM%@f&PM&0T*PNuFlNm!Z+2<joD`*+(;yN3C(I|av|tSyvOkof*NsCQHfH`JSb8zVx|+;GKZs"
        b"kn1J6fGVWDoz|woNuTZepICvB(DnJv6=k;3$hl~26ld{W40}EDu8c^P5Jz`qJNMU_tCtEesVOAFrgrx8nsYjP|VXg9Tq?k0(oDa}LmL0"
        b"yl%J_0|)6uGM1u%Lo7e{FNS{WcI!~I-vLA7JETTO%$OxO*L161labC5Y?m<%<FeOJ|*a=>bNSFlOnTe<lqsRZU*H}huyiuHh2?@k6tE#"
        b"i(rifB%5U)3h~cc-B6(}3#y6fSg4GNb~MOm=tY4>Rq?X;w#)+T+$vNzePn2k7Pkj)xiLMCTqA8lXlr_YoVN+zixO9VA2@E;&qx@`X}Fq"
        b"@)qGhS;ia&%vULT5Xwlr{B#I)qamCeiJbBOitr5Og-#Ll^27TtC>f*Th=lUo!~r<3Iq1d(o8&S-Z-KT;3P0cE|ZD#sVx;0Cnc~NQ;E?B"
        b"gRVL+i*Al*6CFvqE=7_b=(<_Kle8^~j%ow~>+VHZ$dpNTV*ckmo2%$JcA$?odD*@}D<M=c-#8$rs+lSh)l_rYvKkI>e3X<!Hr8QepsMJ"
        b"1n3~&iE_<&s-fZw%&V8u+XXEL5zzM=F$K%G;_r=tO$5}at8@Kci#oYU@d_yp*uE4K44A3He7q9TYfC(!%nYet4_ryqUaR7q{4g_!!FUn"
        b"nx%q#6@g{cVV8O2?$_=Hfo`^;KlOvqN@DMz`%+o`zVO=t_$m<kML<l4E_zxce~k>$k)eL>;k3cx3@Hlep`XIP<q%c}^!ODqf(!H7a~;M"
        b"n%4A{cWtS}(Vson5=f?DVO>7%uQRKv9b$>IRq1#%VXEuNan&>O!m*y)TZ~R(>w<-UXlH-kxsb&r$ZufW#bK<4iiYgV9Qy_ZcYwQP2sKl"
        b"i>Jw<ds4BZO{@)sQv;KSspdzZsa-$&lw5+XOx4d22)KDA_XT~gzGN3gr?^8tS5#A4os!yDx7gNl}gZ}+LRr?YQLoK0|6akWr=i&g++Uv"
        b"@}CLZSOZF21A)c-ROLqITxA6-+aJvZZMxrBpN96vJa91_P8f(F6hL3gg;iTZC30SBMltss(w2#F?I#gxV6S^gzK<8F;r7v?Qo?O$En(F"
        b"ko$CAN!MX|=kFjC`Kv*B6iWa+_Xaod!eGXPM<63@jqZJ=yxx870gk)StagP!;VXRQ<wLqPsd_gjH!^E2vu|(^YO!sD9B-R!e5hR2b4}("
        b"vJo(FbH$>2qIy0?K{leJ(#;7VA!RU<I@2q-;T9A-*<PIG(M3IdKoiW@|(%$tSq>pWrYEBW{xt&-Y1?rWFP38pk`5o)FPN??>N+uTIT#F"
        b"(Vc;v{cQ(<Y;ll?@TKFh?c(>WO4DO29~|duz}Ahfg#Ump^q;SpQuApMr3=KT&1gbqx}Un=3OoR*z{V@xO`Snca*6-h<COJn29PuQpY(_"
        b"4J6nWh7FWNJ=v-N-)T$OyKZso=4QEHP?DkEE9o!$=W%xR3%`Ijr!sUwB!wSnh3~ly<aJDH7d?XYPL_M9_S1^LjIzXQy$e`YsxJ;(Rt<3"
        b"^bE7%+6457>G#H=2G4>DD7%heSd^Qbv15A8V^#|?z9}}QAma30uf2ZGKm>N&Q|~NJMu{aAutmdC0KqcQv&^KUu!c}#3YZXpCzI)jW=DH"
        b"4=TJC^^3lFWZF9sn%@aWl5b+BZC0Rru=pg(7W(8ZPJ{SHFJ?sN5jS*TgJIBItvdXGS6tjgp!>^<)9yz+E0DIsTeo`At6(N%1PI=gFJLI"
        b"glY%}p}&p&P{f0tjR!AA~-My)vY<K#=o*)ah7^kAJ1ny2arakW4&IutCL!=WlT0=`p1u)&zCCP5-6N_DP>+^dJ=(q@V9qvq{`eNTd;uM"
        b"duFCLd07ae0PYZ>CaYa$~Bj#ZRXHZkTtf@MKN4AU<tI5SOH?{3}qAI@Ab^lSkIo9yEaE);mGDvO~&s+!=fc$&t2*LPe@;)&Amb7{u9gG"
        b")Ebc26pU<x~%UFCC9V|Swaml7x%qZ)Q>mrU-4`2tG5qaH-XZ!ec(+>|I+3kVN%8o^^%P8ecVuUW=b6?n0WiZZ}LfE+>k0s@b-bU>O>ZR"
        b"ZR`Wf$-MH0vuWWu6WBPs$!v`W`@kDi4D-Q0@Y}}hS5sAK>;qZW9!43Vu@8jfb@cXuA_d&o2SVsBgV|s8uDyL=1XRD;2MS*cbnJtDAdc7"
        b"%LXY6aB1h4!3AAO*>_*pOKvu^CSPTQQszQnBg-P#fP%ji#iK5L<Fd+OVj8~C@e-8t)dJM=-F(3=J#2W<V9xxy)<R(o&(P2OY;J{tTM-0"
        b"dfsFLu20f~l<JzzlABL)N-6ktOfF(8njjCy`821Fhp7`%B7g2`J}L&_;qwdclakG{I@z`WB99lJ43Kh(#5U{XlSx*zMX6D1|&xHz-PHA"
        b"WmE-sPl9D3)9;BV~uluH!ntb^ToB^cdRpHVz4$LhF9ZqZC`h*fzHrO+aG(RAaEiE4^2aII}om>$>pPhj<yi%ou*r`%jb~Wxby`HWcnw("
        b"SAH$7-A~AG^Ns25s}2S?wUd*y|x6>_`?-Q8<ehLwBtFK2)U3;C%zxS*?RS5!Nkk@YxaBGz!kmy=WO1eZ9-9#_bk|Hd+N1GNrR1ju5P=*"
        b"a0LCGs?U|$O_gr~A{)g|Mj?=m&z1O*XrD4VpQ}|(WK2QHe6HB;qV>7DS0!Cjz#hHuDhqd-&(-a2!I&a>1&fwEll$D~N|=@)R#l%XR~cf"
        b"f9q)7Htd@iZT79m(3cC4R9b1DB-bs}UydxS_;=>!;jOIfEBto~bpM4MF{a)kus&uUZ804*TgYEB9KC?%IbAlSA{WeGYC(O~*cB>|42NK"
        b"8bOb5SeYt4D_RwV)N6zFsWK5_M`88W)LR}~7-pD4+(^CCjS&iLLGb4ahPrYZf<*ALJ=YriJBegdK~#FjB4GWyOCiBoVn3YvYoI%rdAgt"
        b"1$YZfP=F?Ud8uWxSE{{G>Q?Y>~QV38rUo8apFZM?&?^I6$=@<?jD&Ug{jY&|uhflpT6LkLej#GpXvU8aKCxo9MVl&5g8($L?TKIE8?^z"
        b"U>vE>Q^~C@^0EGT!FSkG3Ts3Ib=~t--e@ptr!L_Lc3#@gc$~^`3k&O2;G!?O`kANWkYAYQROJAVIUPooJ@!s2BPe%SqQvvVHmitRtt8<"
        b"$m7H$=RRt6$5k>}YAq6oF=$rrP1A@LL~nDWNovXL8AwY~R#0}5wWoRpK2@#u&e~-Ze^X5$=?7?uM2X~&PTSf{0!S0iTHi6%2AoIQOB5W"
        b"uKQq<7{i><<?XNJ^Ud>c{IW^T@%~X4HrrK4Z@?qLgpimiF=42>xu-d=b7K7N(Fh1$upmg*q-xH{Y)bSR}7$5pK+hQOA>)%*KAN?D}Tim"
        b"TK6~5cQu}e5Mfe*zhswC?5@p4F)TYX^G^V?<k#y|G8Qrpg2&dp8z^!91bGXs1S9$U_<@rgK#jo|L`v$vM>3Qo+M8C}k2RXV!xxs%IvYa"
        b"=g?Q{UQ~oVqNzF3xX{rGK5rlJEnbID{eX(^j%}L|Lr_T6ry2Sb)NGlOPZyR1gB^3}bElyUH!$-A8%q<?)B7UYb3OD=a2zh#^arvv*|Te"
        b"S1(%+#mx0fhl1JFDJ{*DtX0y`((M<JwoXF%S|_%1@xz`6%tBICVcJTlu>ma;npe3J&KZfnvaF|4m&3o#Gl<VC4cQ3L}~OksJM~I?sHgD"
        b"SMKU|d>W~gtz7xI0;@82W4O&Ay@I>(W3aNF2P^x6{@z)za)-Q&rZ<xMH15Ws4OT=o_B)}<JP(R``H@KF%OgC)yNLX+brAU>LyHZ~^fL4"
        b"VkAKtqdR$+uzfZ|rR*f~QG%?g+uhL#JK$&1G2+dtd;+A!(g6j#v_U18I4vCPwd8Q<UTmo!<wPD@fH_&c4k8fDFMyb%!l4IRgQhu_XN6j"
        b"-$n~cme_Z{Y$v=!&1d>BdNoq49b<!Ox7JhPFV^@4zBNR=abcVBIAdQ}x@!o6;;Zs+WZ>ER(*;VRxgQ^EV+S*ru@HmFk0p$K_i%5z|7zU"
        b"SzHLmy~U37V#@0&NpW(7=X)C1^HaZ)qd=P>kwb#W>1N_qw0RF@C5V<Dcd0lzjjB-;!h8A<S_m$M|7#jI=|4d?LrV|0i;cA3rX~XwWnDH"
        b"pe=};>nNNOZ2j6FKzfr)p}{Qmx8zbe$ZYLAEjWV<+qW*%?dNGuqJL7iKY)J_xQ5OLlfYKDJTMIV36<`MA!hr+)Xz0gUXXA6}9Uwj<Njz"
        b"vv+3OZ7a#reidJP$z}~0FSO3>wg`fh&-=g2kIal53Irv34}H4(_f4<eqD654s<JX8zBqA*Lp2PF6A)J%wW&(q1x^***JLAtiOBt7vYe0"
        b"()SeuMrc4`Xzkm9XR2G1aeiPp3EIMlA7}7MQ6S&6>r;qz7QHHie1*=&tdt2o+ks`}DJd%#Z^Luv45({u{YC$sL)R6n&lc1VeFE;m3q&6"
        b"E~<xy5YBu~JkLXZTWVx7IAjk+!k1<68)RXo5`$*p9ppVvJCn*ALB^WPo-6BD=N9Ots&Xr^%r+Pe^sOJ9@0%d(RN<}u5u&3*+nzYN}cFC"
        b"OgI_^e3<ZP!g!v2K6)am^|f*Fb42!;~UA=dSO5cGC<;Y+~N<O&7&(u=VRZU<pOFzQZ78q~_{1b}u+Pc)BqT`g86t-ddfTOg(O^0+}WMJ"
        b"fqCXj^_!nozhyvb0*Juk&jbjJMjn98kdy<C$XI_Q{BgQ;>FRH)7i(t_am&Ma)Vzbn~K*@doN@i5=*`u9kzN9cawEOsHM_nu$AzSZ~~Sy"
        b">J1$ve#SYC{$!#t(Pw7SE{^oV7nDgn-KyKCko5SYLW9DOSW<nBGT?0wePMeuHg)M%;oL^Ah)*Zj2Ef4|7^CqzQx+@3PvkX{jR!((ssHK"
        b"FFZKWJ(Iz4);k!*F*8gFSC-py%v}&`z7O7a8aMjxy*dU}+U<_o{?%N&?f^1cuo`t55Twozvm41#hxmHp$(dx!A9kM}?t!m53!D4a+%yC"
        b"FYCzoQJd~uzI41bguFNamrF=hxE`84;!hdn)J6rbd6KM#6hnn~Wgjihnpg*6{VVsb=`!4k$3+t<c^2>)9B_nm-}SwETrxrWD!QyEMnsr"
        b"Ha<Pun&xu7+^}W~-_cqtY)Rtw=GmG2$*D(j~P>r=4gRb-9N*b$kTVhji{^r&iiAr$P17p|B9M%eDjg!n=Nwe#uvTrsgOdVlvhHLLGuT)"
        b"#X-6_i_ubi^=G-MKM%z;p;vvC$sJC5>1Tde;P)L?U(jhz66WPV(bA)RG=W;-pw~3G#x|ChUbexWN+r;=#PZC7|X`j<SreUi-C<Z@>4$&"
        b"Y;u+#S`G@)wd-Sdv6pvE(DtJ2H|a!4p~Xh1=Adj6_*um5GT~PMm_rggw&bd5pqSH7rI_D9d$9df_x<lmbB#&k7MCMmuzuFqdVz=B)^|E"
        b"=l;Y#<hfFdqL*LKX>vQk<3VJ_n%V$RpxG80`WCz!Zbg`+T+YSxrDS!i}Z-+M0m(ppvQqxP6-yBl4e%O9Vx>}z-1m>9kSx;EDs)<JVAjS"
        b"0k`hNQvvP^-m5HA0O%S!R${R{jOhGRbsNecbIGh@e0?%QOr?c+*-!E0AmP%HBCUb{T_|KZfg1$JO?poM1!kBv7|1S&B@0(Z7wtI|^7Uy"
        b"@i9{GQ$aWQc|tIT!pq<6PEnXF7eWp#~?h@9@H^P;4Sh`&RWFm%YsDXs*t?p1tb{q)9n;vuWO=N+X4@78Y#jq)VWa5+NmOPk`ODc#AMC)"
        b"hKu8=8;*7-O{5shYnZ6oX_vM4lMw9fVuM`j;x^o3L@#+u=(z@h?%~vdBm$&d<$2Ec}nJlIT&oXwFm3u_lRS_n62!(R@p)jYbsbZ&w=Pm"
        b"gUG(e4}?A@;uivC;so3}&P&dwRTjyI$%7bd(Qy|eWn1^|2*zOz<vUHJL(Hn+?!Nt>swW$(#<r?nx_4{fHS?dIdOo@pjPgSg!nQh#4(o1"
        b"k6m3%>Zh)<s+(%bOrg<Bdo$|+0lzv_;=UZ2fZ#GI3kF%&~haN3Zj1~C=Nw<;Uzz~^H!eB$%G66TAYo|#PJ`my~U!8aI+#=%j6&%2rkyN"
        b"Vl#MOAmcH<Lp;-%y602k@{`G^94yPa4t%qf^1$u){dJ*uRR;}JT1V1>%bgtJ?vUHN7yT5ctMgqi|n)Tg5{SOWhS9ZYf;ur}nX*+?p@x*"
        b"4&LdpMIs1NOjj?!u91aUez{9Cv?X+k#tBc;@TP?TWwFx8QrOu`|<ziG!|6zpJ?5g|4A^<V#h@mRx2m>k`05l%CY**#>0po*B1_s5`2N`"
        b"aFjb*1jff5X3TrqvPzVg!a|Ym!j&t;W&Ghv#qEa_&B?~fB7aMB_AGV`B~&24Wc|138Vb>O`egDv-)Jhq1R^?52`|!{<h=nf-^fSWrdpe"
        b"jsrFhqzA{@<z3&4q;yMBEXUdHF*(kz@BhScc8|K;9cLTV<<rMmLtXy;$JzCP7vr8NDDa8jRKfofs-V!+9-Jp`=O8n4jcdm+JQcXKDW<7"
        b"<o8GteZqC+J59h9tc07O|8WSc=6bp`ZKpGAy`N9^1l6Y5FGX>qxqbqRn6>XnM_fp0Ga^od6c5uV_>nsbfB2sf2vx%Xq;LTC8k{F^Jlx9"
        b"=9J&(4Ya64@mO-*(`$+ILGc)Sp~FDdyY%kLQIKC`pQq%;qf^2^PZZy}rw_CmhPaJg;HN^OeftmEamIlE##uH&FT7hmheHjHnE8CB`obI"
        b"n;DR`YW{Y|g4K&9l3nY0fHKVUfe}`QGc%=u)`B6ct1|eKs>2%y8R{HzYL%pwEM1AJ<FlG0Guqq$o28r}P@6_aSVU(^yGEQ+ky#x#gGs;"
        b"z;oQE{H9gx&SxBRp;Ktix%Niz*iQ`uw<dkI=5O6(yE#>HN=aHEW(Ul64~^kBdoKIuu?N0UslY=&k7P+1z&;ClrW0HPvz+8qnPafIxCBC"
        b"qJ(KNaU{r)=x@fb!n20<_9L=8SyTqj?_EYWiB}LkO=~F~2ahoIm$!ha&+^aiG4<RVm1JiY%pmTH3Sp6yGRItH$wDGJpwwr^)C)eSG?aR"
        b"%w$-j@r)a7-UgxQ3k461vhi-w@;(@=dk+GaD&sYrJrD~q^VlqE5k<>mgLqvm16(P%3RKX~Sk{5W~_!ytG9wQ+F?O#>nd4fp1RE1CIeQB"
        b"rR0-;uD#nhBu#t%ksiwEqio`RzI?m7k=K2~#MhL0d{@tz&D>L>P=_FXgI#L`&%L6tjBK%rR0AqU4m6OCG?tv)LH_vHoPvAXS0li*%sly"
        b";sb6*V0ZkwT!YPVA=MKFt%R=iB9qsbz2_!fbMtak!bHg%y`hYS<;Ak|}<Q=bn*Xnu^aZK86Rmm$X$0LytdclgSTSp0~CgGD1z(9B#@y9"
        b"?wb^S)HTEz4E@qExn`*BhNVa=IplWy5=0VKxy#>lwm-!$nFYg5H*0Y5;F9RfA$uw|IB1uVEw=0pEBTV6i^xy#uyxQM*n1(y<W-D`hWSM"
        b"xqUTB2$Wm@c>*AcvS|G$t|jtll{u^02$9jW)_+X}%scD<`XdGd=GOWjS{Jk`1nWPd9ZR(SXAKB)>%V@uWc|0{RLiMoJ%?ibzb<P1Z%Ry"
        b"9|M?ls`tOD#%~7&1SHH*|gpP+xiz#5f%U8*%p`dfVL(P9vIw$oG-uVYNrE|)E@;R0cIJfn4>;E;<@7|Su#})V@>A#2Z57)QP;~%nYU9I"
        b"&W&v+RBkkeuO!?l6pxqRKw1C8}x`W|wb<U{L!u{0>R{_7Z}9$NqTfOCQqG+O`V)6s)kk=uUUuHtzZJs%_%Zd5lL5X(Y#YpXUdy+;f^5R"
        b"_sVggme5h!w-rX#BL`$Ao>6z{r;FVo(b`sm<A<VRz`Xh*S!A1Mb3~RY2ja9Qyuy(NmtU;E}MVQY+sQG@j$&bBA<__E{t_yoG_-k7I}%*"
        b"{r%g<HbM5<F%OPi=&!};w_wR{(q@!J{b{tztZ<^_3{I2twA^Sge3GHe9yG?vcKoxMLI&F$^2=fI0YY<`6E+l75!x53Ts=AM!$$GPRIae"
        b"$f;tVpF;sXkEfKmu`iL~Vn1!1reQa2Bvh9@lU@Z>U9-|~qPfj^35m|zN=;{vPRWj#HPKyN*b!upSsQ;WjF%sQ%R668ALK)zC}UK48#<d"
        b"&#+V{_j%17)Wpp4{Y@deZiW-x5{Y<WS{U_y$E%;Bwhoj82s>d&$Y8C4gIuOzT{_MhCj8g!y{tbX|*}2BSMEqAPVZP&7<eMtb=<|e6E&N"
        b"lP%oDF;W|K*y#FbV&b()4I8%LIC?!>;#B2tU~*}@IiOf6TM$ufFFV`@GKO0@d6!J!XUg~7?Rl_h*&8#)uHy-L;q3VaTK&Jw*+o6K$cX|"
        b"KfuQHAY8KqLP&b@E#;;~hwRru7la;AOuMKVsW?YOgL8SQjs$-*uF_(!xVT4loq!T`L*6R>MQiMgOy(r^che)n^1KZzVP>TTAG`wWBs?p"
        b"whWKl->v3ItZpm??1WXgN?mK3_XfL!&$G0*{i<vV~q!+1WO%he>&>hCp&{N28;c9<`vUluQ*K$DOlPC`s*@YZ-blib~|prt?z7o(1!#t"
        b"PX&4F)!n0_#2l-R_=|($c|b-px7oQ3iyn1og{gO=IWB(mWZI7A7`9apMsulU_)sU>9?|^Ftdnt@%xPWZ!BLIT-|8eE6%Avu3r}!HNU9t"
        b"=#SOVTkZ+)EC9m3@ycmZpq0^~#W5~Z~Ro_GHoSXV#EWLQFsI}$RDkVgmq_?A1nLPFm1IU(HIk2k5Xda;m<#_su)n$`T-@^vdb@Cv6$);"
        b"BYPMqH4%=N4O+&JUBxy(8#JV1{G$&4(7Wvkn_qDToehYX`VdRSU>>}xu&77Q)*8PD7pzE+WWr(4XbbcQuT>cts(GoWG)zy^`eIbGgtkn"
        b"W}}Y=flIci4T+VuW0q5rt73u0i*YA-owOHF?wrDZC#=BV;3NqQ@jVxL{e=z+q@Cw(}7~8?c7K2^r=V`0C6F$+;0l>pSR28gR!ESy5vn5"
        b"$+=$w0V+XR1+37d$P`)N*EWFu?bD)G)6xz#G?*Wpu)Bm;l#jovj@_>9Y)eMu9(%*E|m)b5rxL?aNc(V^A{4H-21S!Apz+itb#Y8c<HaZ"
        b"oHzeSJ<ODDW8R)HQUB0#ECU`1NYxL5hF151Lk2BXn`YN}dMsbHXob**XJWU*#3G`1$bCrr@AfGjoQdqt#c%A;;C$nrg(jup_TR)<GGHo"
        b"tWmv5xy089`14Ahvd6U$RNO#ExIV+2ign{Q34o1xf(VbUAUpyaV`%~~BN?@(m7nTpgiwmv`{$kY?IZ3VV(VvzNQZ$^q%?IIGc72o&f`E"
        b"@Hx`*UA)K%35J(JS?JDmH!E}Z+LXy4;tk2ksTw-2QQ9|+4|sVWcQv-b>3CR<IRMnz;Dkv=N5MU`^(<4x9EUu_>>j1XC>O&Mt_G8a98r&"
        b"3A-RN-(vi)5}7)a1Q}L$X&?chpB-(aT@)ie8`eicZCFM|K2SG`bph*S3;zhqS4Uc4?`OWxFnxvlq~8EyPb;LKpoA>0+caWC2q7gB9805"
        b"tlY~ZgGy|_n2B!s!zN5I`B@fMiTua%lYe=Rbk%1^A9=AP*3a0t>$K7v-iWbXZ3|{_kON$X49XxBW^FMDLq+z;Kz@xwMTIn*1TWTk*4-{"
        b"Y3G3=jRe3&o1e?gRF}yF3Rvf44jTmu3qEpnk0q?BVkcCA0{(#9C4omM0tHdP9l6Ii#dvm<0CmVKo;?b=mRt0=(sRvhuo>rGbejpfO?p*"
        b"9$#uosrO;(DI<`u#!ZQA>14j`6Z}oWBclulP6r!4;<Z^;KbcX{|gt+lCr6&Sg%#gqeuasOMgP4S^&gZDkv*$UAYa7xKU-siCOPxa*L};"
        b"Q-ZOVLhwG1^iM*uv?m>p1dBslpEi_4F&8s8f~erQPFqHwz_gc2jxm5}_-YcqZKMLJBhk8n_o)EM`@qOGWX3nvB8-4s-v1?=|PQB{J#5x"
        b"*N2H1y#lW(g3aa^H=$5F|jfXf7%N;+O;ZziHH!2NEFpIZJ@v;8H%X;SPISH9IIsfFuw}S}@HW#=pAYIg|PjM6l?082$h{>E?FB9ac2ef"
        b"`2pKVI0FTXM5*gt6jFu9VV}tb)@F{ooC!&wV-LRmr9aq<c*0a+!8QTu-#zNVrimITq;@Z*P37C8!V(URqak%nuBE*NZdqynI(v0N(u-c"
        b"AXnk?V{vFbv&rk+BSPz<iLFJ%dR#wJaV`DnEcX`ww2W28L<@c=7i4}VAumkOm2v^#B^nC=yH24De6gHCZ!aq3+CJ$)ma=T$WWu^KOo-T"
        b"kbw*1+%CPH{*dWOV4~x0aP`}580k3GXb;?2RK_So-0b3DMeI%7Jlgh>wyr^#L>PuTd4JS2%h$>Hh={0wASVs7C){*j6qXtBjI7h~eSZP"
        b"_2B+BjYB4OVB0f?1F_IGm}ojQ3<_IF)X_D5oEWaEBYEnWOQbbws;7y3Mn>`yQ_@|?OH-^>2w4@k)E-92w{hUsosy{UqmMC|xDSU{+%ex"
        b"3`dCz~YR_Fh=T&V(gaz(B;#GBeqilZ)7|^3T+h&0&%6%r5@Mzst|aB6fW;iRRR2W)b^M5Y5cwF9I}-B6f0Wq#~&P6h-Xv?`2U+jfnk<*"
        b"Ksuw`;FfnpXuH?>GfX3ezW%?o@{BFiirKTLd1RxhX5(`8xgxa<ht-Zlc^kw*l~T5EdOX_<|`{z!^5;9_SyjWd}Utnv68^$aAi(>^wq{|"
        b"YFFk|_16lx3t?qmz1vUa+DR>^G&S)w3woE^chXHg5Gn~_5*)f`ly^Q0^lAe%_}HnZ<m}o+hnXvtGzm$szl+|WsK_TTm^s==2$F^J4byH"
        b"xIUoQ2R|iUx_X^glD6QTn<7rBY<j5mjNyc+SgIrp0^qpvBmDr=l3b2sVW*z)jfL%GRbva91>t4j(9u9eeac+?8OPpg!y#^rEda?G7B!5"
        b"gP9^l4F41y8PHzmzAGh(2A%4L#`6wylq`8FlKRSpV)Rn5n7K7ebyY=Sj~`F!%z5ClXc)SRGbFA7H9o{4<%scIX11&pu=&4f+-YHw#3n1"
        b"Rqm{x3lZbQ?pSEXkEDZ&gox%#eMK=%}$nfv8U<!pT%)#l<zFOWWVtX!@oZA``e(aeJC2FMAPY*h_4yX;)2{sY$zPX7r}XfP7}se6sb17"
        b"8Pa+Y7}hC6x5krkaUWoQ~F)5D1}1+P{C-a-NhE~A(gA*RXV_iGaW8+_QZgXLMDEPOZ;oYB@UbY(!J6i&w^=*26gfg0zhQ4=OXIo?Gic{"
        b"MKg<T(kze2U<5{KmtaSxFGt8=_w6V$Sbq5z*z|Jv)6NIIh99fgqZ(xJ`T8s}*uS)h4E}LBLI(d>A0mTuIz|TTN6E<G=J%gQ23x`nk~gj"
        b"m1F}ut2ucjp)E^~p+#V%wTz)Be<7NwAb4NW)-jEk>xKEVG|1QZJ@vqjdsNnsmT##T00}dEDLQRqei{y6vO$o>vk%9k|^8BKBrsH9xdVV"
        b";xwasa99Yj*uP*zbqISn+46;&RGBXy$VNU%tmBtz5#WI<?h`S$*t#i$pTpR0lEFsC{Tw{q{xxu`Ek2^q`3#+P$F>ju`3FxW4KTUB4qa`"
        b"9%_;0fa&_;S{#d^r+ozM3y*dFacz{7GMq#4B9Ymjil4>&tm4lftFj#N73LiYVLdF7NCfI3HC-`$Tyy9FRe|t^t+NkEv0MR=Q#kG9$xD{"
        b"-)9t85Oyu`qXkq^?3(}iN5@n>LX%0knb{a6t*R!4!9>!zfwq9{}}4yVtv$j#*o{N?fT!M+O&_2KhCWj8;9L*1vom1wETxbFI%TOrQi0E"
        b"40_DI$-8B1#YI9)N%~Q7X%#kxGQ^__Zc}BSS}2m;g6US`0Yy8VeoB5?J|c5C*@HyVbp_SMzEv`t)YO}DZMRB^a3Z8IoBN_>JA&$*x*MO"
        b"vUW=1QD+p2M_K5^w9oo6FtPqT9`?*7a9w)&vQEKWfk->D%b%-HKj5FyKTX>+gz|!(>nbrE-5$Ce%Nk+fp!kTN_8TrQ3_TuMW&Wr2mzvd"
        b"LP9e{z`B?qgSuY8ysOto4hm~F?s<w)OTAO({#73whL5-1;{f#|7+xGjMb+{66A7ViHfkvKHZrrdTq0{5dnqk%*4tbOXkvj$^tlEL;U`i"
        b"TBfto=dv7`6QGA?1JEkdmi-Ki0<!n+?Pz7-E>q=f0o6*Y)G&=H=7e0Y2>CFt|AhPn^Yr)7Ya6Rj|iWni4;z%^0+(M9nkuh1K^(AF+oxT"
        b"#1?`74G^kL53G*mRmV`zOPXMB8oBY(h%h+s*5WIyM8udDxZY6xAlrZDTaqGDvF@i@!3wq5JfE7Xh*)Uxa>S+LnUrE$lt|x$nCv(*oh~|"
        b";U+;+JV?7(oIL-k4AK_d)8}6tq+OKArt4l9q?IQoX<!@wos%@`D|Mf9f__ti{(~q%5BIVkhr8ML-y+k$CNh1r?MQyx>g8o}2q=Sal7nf"
        b")i_IhGt^^;FJIUt4)~gZrsungz57NOqm3{e%qgwe$+H4|dK@>Lj>mG5MUsRR1D>jcr?HJa0_@KZ!kV+V&)2V2PTakamE^s!;8~y2QizX"
        b"nq>>%P3I)3VL5OZOK<S0jgH=JOB;Ms$ljAMrf1GuT+X)}_xBi{aOrhU5pw4Q9iO%-b!byN0QS@kX_s3CWlIFBllm2n`=rIJT|?j?r+&)"
        b"Aa0$aAB*LK*=P4>3whU5qrKzRApBha4$%=ZDB!6~?~FsY%6yA!b58;(qp2RfME&Kc3~x6elW$avRuMVQ#6Dc%|k<rr!x23jC#*$wtpO%"
        b"JyhdR!|K%?Sc@ftovf(fuFzWfy_yPa(nYjVN^xWydL@`bDFr>gD;Oeccc11=-wsuanat%xgF!4sAA@Od)9eL!~EDvuWjq-B1soeplOg_"
        b"tl6o*_oQD0u+rvtIeW~!nN0^an~rn0kLRR^MlSDqx84L!;i+)?dY?x<b6KCA&*IZdKXvXP`?$6ify$6&@+v2cJ<kpp7CK<mamTac#>&{"
        b"wFWqpAv)gv~q2bvX`9;|;+vUz8`=AlG#!Q_BkanOSr{AMLv+K+3vtrgjS)H2}dZ(z+Hf*=+oOh9#!+RQs!rd@1v5To>`f1>n9duZH;mU"
        b"K348<0LyWE(&zf(EK^DN{b6(7h#l;z+^U-3kj+3dd^4kiWK%ZdX9H?k)dPri(gc9y_xyNc`8sMvjK=sg!F_t4zTk^OL`pK?FR1i}+y>F"
        b"Xi*n#rsl`kc5WJF`5qf8J|tMUl=`0#8l5LM#OlPW~`&OI9B?ZMmw3`2}k`+{hYA%MJQ2;g^zW2IUr$oW2fE=z&K(Wug7RVNUYurlE!b("
        b"7`KBhc7ic?%7>tuu^-OSzafRKjiZd(v-}(nA^+I`$G1NcE7ln0P|@XN^xxsE~@?5zO?P+*f_jyP=ZL|y#$iQkk$RBBbL*4akr$l>!(b9"
        b"r?csSxM$r)<((->h9Zluu-LO^=w)m={5!KI5*zq>IPutrKHWa#MBN1B6nL2HP4;Pk7A@6@Ny&5|7-Rl)Kqz-}rAR6JMZZa=vD4qP#T&!"
        b"Zj(#oPyKR=QCc+AVet?yQMS}}Q28;P0UduFj61!-ltVRGzg+5jK2xM^)QsgN!>2BEFY+5ikL8fQt_x!7KlL;au5}A53w=(ajsVFMU*Tr"
        b"oitxsUV7i;4DpFzR(=Hr$6vyl03#>u`OeCh()Gj0nXCMBZs#N9iPW>j@+qB)iT4Sd!YKoehQBPWe7A!VFeqVm&An-os%PTIVs<ER65o>"
        b"fvmz9XG9(nRv^GFW0`JfrWjT?>SJoOc(2Z5-P-)t1>!k$v^T3rpn8ef7BvHhkSxmPL~7iMtOaf}ZSTE1<*V{e$+q6~7AsoQU6C__mK9#"
        b"Zo$#Y&I$RRxmgJsy!t3-Irb<TdyHp_lS#g2lItlp|2h@je$G4zJ_@WKU2uB3u1Uu8F=bEsXU)OzMjJZVXo_;&?Ifj8%f;XzI>wvO&+bR"
        b"LP(s8CIw{8GX`@xf<DTy9UV<Mq=0jV+!7>C^3OYKleEh$jmcGK69Q$~Vlo3~P@$>OO@!wXQ#X8`=CR$7aqs-<IVqH4ID!>uFJ|n?^*-H"
        b"m9S-~5H{&{Z3*ehj#!1^U0G4}=HxL=`z0AhWFuI}ySx^$1$Rgz1U1;LAfQ|^$iu_pmd$!M~CPjvB6Oo~~UQ&8C1c_7?M#5@OrSx`cubP"
        b"2N2X%&m$qA!p@z2z9zPdU-8|4E7y|(pPG*pNr$S`1O0VmWGr)lC*KsQ8&@148ehxs?8&)EE)Zb_jhIR}9*T^3uUz}!&kekNS4#sjE>YP"
        b"%ov5qqcEoN!;ua8|wXosuc&i1*`aBHJT@EfRuMTg&GB7LFy&#LNIVZA{4%Zi^_M@cdI3uH~mJU6-Gi|COSCeP4fK=x~Ff4AeyUW@yaBZ"
        b"<KAe4btGP5nk@YBwh!;#qSL@_$bU!Ggvw}t#xk^jLH`zcjUtoaiSRj``b80<1MrYcuL7hQX;g`wgf6X0*4fNOjAxT*!#r}0D+^A0aA9G"
        b"L>vQf)`}aknQOc~F)i<EsriLZOsYeZQgip+Qg&ChKBs<mp|sDc=uj&S9La($QYK4c7=>G)y~@9mpk?FAJY>NZ5u}+^X_p1-ap5&f-Y)*"
        b"+SY*zH`H=T)<zq?;-YFS~Q2L;lS2$&Te~aFi+s?7=5X0DOG(%F++#oP%oz2lYAT3-GYp>cs<Bw_T0_04dllM4{Yyz}|u9BhG234UqW>3"
        b"xa=(ZP-m4_XMVv0H-&AlCXnH6TofD6Bs26|eQvJGfvCqh!;#bU6zS15pN9DZGZ(Uh`X#-gfNli30RQHhc&GAf=e$ba%|fi@;CfO)uQcm"
        b"<3W*t;@M9#W~2GR)Ea5(;uiO@39DHeWP1G0f})#-{%_IV2NNvrfK=1}6V9kz|ZFA!+}%g2-HD8!bCQq@=<tE&NXD`9LrETBvi51TwsB!"
        b"GQ4%aI?>W4ix&4$Wh|#AnD3tD6*AmT$wR>=A^i_H~L0q>BpL8#;WFF9K`3qq%vO+v#y9JQ*_az-ZO_m)6eA~mXdiKsdS<}Qzp_D-Hfg="
        b"ckwt3Mqfsff^EAG_}5+vW<7x%K@Uvxgx+lPl>CH!m;A7w?66N=K|b(LMb7~=3*noo1w|YM0EcLyt@5o9H_DK0F?H&4hEz2p%^7nJB0-Z"
        b"oLni3*o05ca(IgD0I#+jhUP5|s9<iV?@p0O|qA|&MBiEqiQD5u%tpA$Nu>%#}<1Tb?9;F)QE@2UBgquT}G(wUi5Lga;3VwkLLfgloslV"
        b"y4mh1g1sUk#`7c(dcTsKI0XzF<r<ME(e-d(lR<fD)5n~4&Be{9XicCr31zjw|m?sfLxce=|}D2Mo8bfd(26wcE`-N6sg#d%pU&|N|1hk"
        b"g_55ho}1v;LgptCq#iS)l0`(Ajcw3UI>*9)(;&kI;4sA9&8_nN<x77nUH?Y4{UPX1Xq61g}UonZf&m_Ha#(0}alwaTLAo$B??#OXr}vh"
        b"`7{_kmMM4RsN$Ndt2p26uY>lFN2%N-`sY^dN^PZ?ujK(9iGFk(@!67t^j819QUdyThV?o<0em1-HRblp7XVIX3ENa%WpP5p6G}uJAHjb"
        b"%Zx*1jFan(i-LxjQ#QQFIOT{Jd7?^jt%D`<DXN9#7-#1L7DJZJq>~{{N5DzZfpjui=ZC}?BY3ikDM+0nPpV^z+O>7fP9m|kIQ0a15Fhh"
        b"rx<rxYnv(S#Iub(;*(aaYb6|ZPI7oElx;*4xUBdx1P;_F_tIX;85P9lxi*s*VtV<Ba`7r|KLv*TQQ(wnY8)w9Fr*}Q8^6cj#?ud)vfGy"
        b"8Nvi%-w5F&|QGzhRG;KcPy8ieavm#@EBgTT|NHzQa63pEJq#~Oq$+hOAfAK2W0Xp-tRMB$SjBOJ^S<23smOXNV>49?2hC^4^$CjONl!S"
        b"vTMmRKa3(2J9w7lbcKXJwR`t8ryT1es&jnKW6_oo9zSc{67B{yoFbleia?JAZdF_#lUEk#}f(T=$uZ0ab%_dFx96$_+0wdCYsq**}=Oh"
        b"E;>jdDKQu3Xl*&aPKRQdIO1bO>i(M`(405_5H{l_(o(+s|rh^B))39Wl$kM)>1p@9X=q{oQW(H;WXdYKs*kXJ0WcG_%I@k|Ha<c|4bJv"
        b"%kTJz2^7%oh<Rvo4Nf|x1g);2<*H@g&8mjc*6GhK14PS())ADp{Qch$#PY61(M^GjTV?R=s>ah`bbDWLB%*Lv8eIMSRj?p^urw`aw^!l"
        b"#Wq}L2?#G28(dq^`<E~O-)ZY6=|BEV`_Ya_Z*S`YYdw&wT*OP`99!ZRh)iT`knOvH3p&vy*=6;lD3YHcNADeP1&PDQFQ|>AaO4C}7+vY"
        b"nVo!Py;8KVtq$XRca$Lx=(1D7R)(<zTnX&ZW=%Sg=J-cH}4@ra-u;(w3T6i48!$UC0}ARx1d5)!FPp1?4d2TmMgNCGzW37%3+UVf`4|M"
        b"jX#^CUPv7_(0eEZ4Ju1(wr`FM#uC@uGp{Jl})bIR=(r79{2AY%^<qo@^Y0q`tFTCZ{H_Jo8f~9dr#unBe#HI!rdYe<Wk_ikka%p@1hDl"
        b"w;@tdi;i`<EE=j(cHsA;&}T9v<bDpCMUiEB}B?C(^f=G5wFqDREkW+GMIGdR5j!XWOx!SWGVVWrdoDC#sdOY-LWyG-rUnMjMBMnB&AIo"
        b"v*hl^BuLrak=l9;T&L1YM@X}YSNK{QX3JIovMpXg9HouJ+Yf3Rwy7^-F7cw~cG0~NPxWC@1LDekQG=&_64<dy&jv4u4^SVLItzkkxTA?"
        b"9B;pYNJ%JrT1MktPtW`W=HP^%PV{GsT5K}BM9ARYI9{e9zWJgj(nGWT(9}0Rt^Qa*=_^D)9PV?Pp^XOV!b^FK$cm1wMb-Ji}i+#kmFr@"
        b"(pJk1!lm9W*4R>k|~RIQux)jw|D61anPQKz>SS($XbiWAuDZ?^|&J)KP2*behaYRbcWxe(;j%UOnMJjr*`0+d*NKLhV+F4dSl9a{BD*<"
        b"53!2VdM&oE3o&@ON~R@*v%@f-(={4p>1voUk-m3QJ&8kUEiy2hC2~>lIMYU7N&V(EG{VpC%BSaP}x>f<aipJ`bm<$^ePqdew+XmF?%PR"
        b"3_b@{$ZC(A9$4SilFrz1X6_wW}1R6TF*HpIgYGmDg0(D3`0@*V>p`@1yO$N)>}d<qcklwd+<#&_ReR}Jr{|sOUiW9j6Ip!+k`g>X=d(a"
        b"A*%ZGqIITa?C~?EgQt}6<C+_E%{WQ|>l=KCoU%tORaUMfp6{nNWslk!R6X#-TJd$7vS&~%z!}CY$8{h7Z7;rOpPrRVxR<w6f8He@o#>y"
        b"Tu#xZUES*LX>AeUhU6Uj$Op5dHQcS3uRNf}z&pL1fllIw!PFi^*$a4Q>(JN=z7*P*R<Z@<ZHFlUHT#~{WLsBbgihA;j6*r(hn2XM6WSU"
        b"XQXpH4}u^sm!3Tr8xlhrp}mnF1T3>V3vbZ{a_!zjy()*thjw0XNp<MrfS$-AX8hkuIrqfGj2t$2y%4;o8hx62sbZ>~B?N<6{j3DFQDbe"
        b"=T2{}oqT3a++))YQhkt`7l0|126vEwdq2QtYypjB-IwQQC0ZS6J0LuX<@Z)G_YMg1q`{>nPK!Lgl&(UWfMhl&S4sKL}n|ScfXF`_cYr6"
        b"yPKVQ5F>p8M%lYru_4LSRAuRiG0yb51W~+!?sA}tYi1mZ8aV%D~)ZpYQTLAp=xxjG3fqv96-OkUcJT2wPs;AW#4Jgl!$N=i*4EQ7Mjke"
        b"V{!IMRZ9<<and9{RhICYX-t%awCl|jNLWhPWYg#TV2O75Fr?%Q@_6nCiRb93LKe?=Rl`;*_m~m>I`pDUdYzT$pxmJZRX!a6rb(0jc*;r"
        b"_X`Ur3arIWA@VyAr!P`>xc8isI5QEfNo-#*;7HubmDFZ6nh<%fxPxzg@6JQlrV8P{wk!Cj3&peC|eOof`!f8ay_XBg|8>1Y)K}+*Gm2#"
        b"J_*{eLp(R4`k;IrjZxUSzsth;gPU2$sz(=}3XDv=OsKRln{qY;s{OS{F}YE#NT-yP$02fSVUM2<Q@)KbXev9_s*q!GD|s+5y}1PdjR+a"
        b"NHq3sds8MQx;pnL550RVLau)%-J5H`Cyec@6>KVusZ8)UCiAj8Y5j2l8FFuNd8FDOt2;;gfh0l&*Fw?(JMLVpy&ov?#WVLtUIUNh;9ce"
        b"s*|%9ItCJ#$3fxK`3q#Yw4ZF!f$iA+RvCXrUD$aGxD!1f<@5CuR>STK;GK+yq8Q@_0Z>M^^w2Tk^cwkNQ@)*sOhCu;XruPbt<iGyk}Q$"
        b"l!Eq*1e~!tH|!)-Q&rtybCX?yiCK~g*^tcUIUP8&XrLy4Pka>iH)#!>H0SdqYH2!x(18L<ps>iz;}{ubu>B?ex!5bxj_n+*?I<5fug|N"
        b"#DUJ|rnXo}i<EGzgg>ug`>gIez^_vtNwmsi{Lx!AG@5|4(pJyC1LM8?^8|jkht4?Y(@RZUy+4j&2LOrZ&WbN2KjoweUZqV)N(3H4<yLZ"
        b"O((2E}X3<Aad7{qhUb#hPl4uM-7tF~RX{WKh{9CxmA4b<%>8<-!NX`an-726?-=xES0{Y8@EIq(AArH8`Xcjau%K0RB=(E>NEHeyAiKc"
        b"-%+dTCEL7pq=i9E9sa{ZCD+jw+|iHH2tZO*iYIXyoqC1(A#1{o!JGm~F}?-JeC}hAX(d`|gh%;R0y5>Hb*mu4Ytt_eY=c?kU9$z5^GJ%"
        b"%8exzz6q!s(geJO_27zpUTxPX2N;b`?;LMrW|@d4d;RMj6F}`th9O-Hu{?}`k&7jJ+z6yyRQSPH#wB7(h}qKh;xIPiB@Z1!H9H2LV~rx"
        b"k=;_Fgs=ZlZt(STm>X<Y*->urYWjzNAUF7S`K8=oW|=OJ>J%6b7hQbG`d4O*?Df;2N@E!I^UK;>N<E#cnjqcto*HVcb$0b<Ud5Ny))6y"
        b"=nz-O3ks%|C(52mpd6K+5>T#as27r8l2acL-jDLRWGR9GrIqW#u7d|L~3(hAEc~42mBRL(pF}8R1(2w!ki}Blw@gMTB8PE9(-Te$jan>"
        b"f9OSgBSY?7|eUyr_=?HJ*h;76I(A4FNB3DEM2@AK8*20LprfXNFaZtVpUd$XZV(*7VJGP<DyJyRK_^waICP!B<30W9fBGOq~IZrVO8G3"
        b"wWe<#kha$2NsoJvLszuyC{8GU@1f=qV(!pYVFB{kiS2t<oZ}^;DJXDYTH3_3@E@cdA&zuOBbsq34W}$*P{{bVt>LuxM?xhpGo;8RGzue"
        b"|Vnc{FZFszCB%EAD2DexIFB|aPf^!Oe^{q%~f#<O=3vGG=$dCGb7*MBgFr}5hBNNd~l5$b}PgQ%c>8%d?PK9ZGh|V%h{_(>ADc7Wa_AK"
        b"g`xd0CtV!M<e`)<H>D*6nJ|wMT|Q^gqb2uR;?nZL!g5tOp@`U6HaxJ5ZJd%v!OJ2yc66guyHT#6%_K~+rJf*0HnN9m`Lzt$-}$k>^JDM"
        b"xW9@!u+C<6=y8NWd!yJn6?VLc!rIWmSbf|1F^fP^!11e~<iflC-Z4_+MoRc1Vwtsy;=3RbTgO*C4n?12c?r|@#$(?cx>1Vl9-mQ+gQ<v"
        b"o^cS?D42f0%zALUMc0wla#O^v54aEYK-@Iq)0*J{hvGu(P-(lih;XnCeVUAlfY+)l|_xG>mixd&Sv=;LsR-^Y%rIm<KmLg?5$B>F;Jv+"
        b"!)_7_W4VLd9oLkyZA-cq=d`lV7+7%)#>zXYi<%OgSQ~WWeL1A(|N+cHtsc8l7-@-J*;qSx#ocuE@6TCQSNy>GkId8%Jv}pdCGq!qARg@"
        b"Z3QDG4)}=6bUH79`T|X_J~)F9;G7W`IYO7C_5@8UvT}Md32;fjZQWE`w-M4i;LwLBp#AwwNFHs*Gx{FZjP8?g=p!I!@zOdDS88lE+1&v"
        b"qpJ3Mn9-a}s?vlwKMyNf0sbkemvLBBi*ju9+ozh*uPJmq$I@G9Tm%x=tpMp67YO+%Zox^&iJGmAMiSA^w<FFNmE$`Q^SW1$|DUMF&3FB"
        b"jKDrt2np)gquD5-+SZJcOiS+?;O^Z>i?^{|VAI7`Uv>_=tTNuk$LXf9waH&f?clsrT3E4!4L4d*9GZUZG6jgaOg+@1JL;t8~SWIK=Ysz"
        b"+b<HG@+8w{qIyAE4+xO_+`r+-14Aoe$s6I=O@$e$=`gU!Gk+n>QAvHhWz-uJ+fX_UE3?CGo3c9%Znt%0LK!H)nEdowM@#YO1aupH;z?c"
        b"2}E+=HJ_ZGR7I{}sbpD?vV6PL27d!iLuYq(-R_1=Gie0{HV-{Z}!>k^6@sA_My_X}bw^om5{;2lM7tG9*0D2QXS|Qo;$5U3!IWYZP!mq"
        b"w^?Dbb`PW@hOhk=yO94<=S$586$OncOy02eGpS6Xp8nf0*!4o09yxBWbqFacqz(6I4TsMaUyllL~#0k+%+9(1@8*asa4_2cg`ak_P0xW"
        b"$MibfrmFkP_DzZoiwD{_UkP9j?P$P3Vx<&PY<M&43m%9$bi5MWgmOY9{3Q}yX{Ow56=;7q3oE@Qe=<J&bDdYPfjdxx{lK~qTvuNR1dNz"
        b"nBQum2!p<lcMN(d4lC+uGm>tg&Q=1k^d>B!+WeE1p`K<yLD4GkT_Q_O{(^XUv>GsKz@LO3PjrPgQ6&%g0WrFSPlXSsWerlHS?Cg_9Eih"
        b"~WBX9&&iH#jx!0pWrTz(J?Uq3wY{QioMnoEo%`c9cvQe>#y>i0rT*r=s$`;-WRQPlz&)K_hf_Jgs%zmU#r+l1O3>Kp;x#^3v{E6In(D3"
        b"x)4Y>c{?G0IR9_r|F8&l;m{2b9ylW{g?@!+$Q7d=1W-tyl}}+U?hOG&Ctow`K5$2as?=1^SlE(VWK`$FJDPfIF{uaTJ7boaHf3fcy|T&"
        b"ld~MhTm|OZ;(6KUG~Tw5Uc)P<j!`z{aSn)GSa|f+}4uqxFl>lxQ6I!CUKJtTbHX@4N^;?v=2CyhC+G9&SbEE=18(jTse|_klKoS@!kIj"
        b"YjGR}?IL1uzg&ge@JgKYU8&C#HSw^&jyjBZ9Lr#&>9gr2ZEaei{t;VmR&Ru$>-*6(?4ffhVn!;DkbgP!+AEXrt`#yvL?%*GQ8tB=oeV?"
        b"G3;Nb;j;h6B<j@C%ob*|>JVP<>%tQXe`d9c5x99i|s)<niJ!uJYFO$oaKM{dzg&tZ0c85w#Y3&>&w?BDD+96}X*QeQf13vaz>~z489Q-"
        b"8cXA%l@zM-|5w;kQMFUwQi9FozdJaZ2;>CqO4z`A`;IS<Y4k0Gv}mPC`@>^{2&fbtvG>jUjR{IM+4dZ69E1?@gxa|haeh-&(VPyHaQ?>"
        b"<#0wXN$WRfifybRDOPM&4blj>dLss!qz0y5z0v1Z+~cI=yv$u<4_9{nXJESozCp3K;30%-;Bgk_6lZJCUnTXWR3pK@NK<o_pr8K50vET"
        b"JE3l+UivF{8WP4ZyW4?gbmgx90a6^Ecd9E+;uTy_fmWvZU18^gP(n@|9EZBmiw;!V!3^y$SPy^B0?>tTk<Y9G8Z28tws-S=jQokC@-Va"
        b">DzMouKlhC5H#x89KVKy0B(zqz^Lge%mY{qE}tJ;Vtsubkh7?b!-x!9Ko;c`O2#W*EU}fZa;9*h>RinD`NkJJPZBlAlK)c@MK3%CRXfE"
        b"##}fRO`y|<1+9X-Sq5}mHu;_@^6a<N(?dZ68$6w-XS>`V>c<dJ9fp+|*tb>?C{?hqkC0~lq%}Df;b!d4<j<2aia=eJ|EJHTZQMgo8NYl"
        b"e(JJiD%*GRB|jDTU0Ww{l1c&&}({A$wA$~dRbCMGMMjqs?ry8M;m>iSf1^;GD_&C?OMZ^8QoMb2mxhOl=@tf3~sKas4l226`*3@E=Pl@"
        b"K$?^83-VavYlE!5AniFb6KIze60jWLx>0p}Kb*iVg*pltI|4ZQ1NmNuUMF<u{EQa<rw1VOM%2eIf{P!juuhzs!B2ga_0YEzhi6T<r|Xp"
        b"O!|pwnQ}v;lzl>Vm7*Dy^w<D4nbflM$UX{MF35cCX0^kH~<BS8p%Q&GAMFg+w3}JER=`e$2`|4a18;zA4^;tdFyYH>XT~AFWb@fXzBWJ"
        b"6BL`OgeY^$VW2|Nnxm-AqDgBXi0!#VXunr{pJSg4hW*+TgF(w%xrPC~$479|Q8TAjQn$Z0b8ZVPR`G%~FzTSJYkvk-w8&G0D*ZkX_I?t"
        b"{mmVQxUO8>x7DPDPUDfG&p$;#|@GE=)zNmaf*d^fK^vIZISJgpybrNqa_4zrvSr`Kz5!Utmb6r2fv)a=t<uBPtg%$u>UWnxe03gc|?Gd"
        b"s%W;>Mdlj{NBrY;yY$)8_uuG`EqVV(F)E}3{X#Dg}l$ASGO3`~x5VAq_kKiu?{`>8-TO0LX<M9G=NDQrv#8c`?~iPF}M4sL+Xg=yjQ+z"
        b"uGE8@{bg7HITY#MHGRNq?Mi=d$Nxu<aF}b2x(0Jq8Gp9>sXMlR2wyNJJ)z@*bL)Pz2Eo1zAwVjPqm-fG2|<eslBx7H+=sX#z||5~V1)&"
        b"RF?$Mk_V}1RRt95~+RX!ZjN!3C`gaay7$TNE+p|FOPn&=U2YH#7Py&#cp@L+v$BxI$I2&8mNJ3jw1)~oOP&eLcWA3Wv&z_lZd@VLH(mu"
        b")u$7YnBCBMWX0@yyTN$Y$SWYN-ldZ*HPCltRbUnYQ>snb`$>a0c>lD}fC&&H-?q>Id{Tz->*Ha3h%1Ofc%8*BL1V)`n>m?`KVTp^yC6E"
        b"~yxpv`cy3SVES?5fmZ-Oz#Y@hrd+O*F$}pa%H}Rw=!}!K)#}y|RGhrBSHEF>xo*B0m!tnGgUP!oatudoHWXWQ=>O2ZPa9ucku&HxR>FF"
        b"k`iba4ovI$P0F|I&pv3IErba(7s!VatZ86TrCaRit>8{dUbPbEi`3O8F1Au2zwKX3o*C>0|ZTjN9Q%!*2&u6P-{U1DS3%e$66m0~3-YI"
        b"7@!$~?(6xvjJ2j1`{mr<9ikoN9tO;PXG@Se4*F$b2>x>hqg&0`aH$T$(4VUQ=>@AfHP4NP2O}qg>@d`#W)%t$-Mk>inS^>LFxNX)c(#W"
        b"#WY$^CHvj%7nb~n0owN?sb=>ZIZA5IH?!-UgzMaKQ~aSbC{8uqiR)b2#8-aNuP!$@}TcE_3)#cI5eMqlqT-~A(_DDE2zVUKqoU8ue~Ub"
        b"*z#1g5KduqU-YNK;<nMfPch{%8W89;G5iN!bjFB<+5NGR=+i!56F<jIuEiqgq_;)uHxeihYXdi(z~HIL9jmkjxrJPXLmfKcS2PW0rdHC"
        b"CE#+Opc;<8i`==6ed{&!;Gy^KqCslS^r|pUxq<4MBxn{=+l2-X1<AacEYDiNjvquNsr5o(wHh_>kIm@P7h|mSbm~_be395Bt{@4U#9zi"
        b"iqMc%OLtc2qw<;R52Vexjz5F#*nP&f-nYFS|XSsd1(V*EkU3g^kp(j(aG5yL@(>B4#yeHMc)NG*+LVqR4e5<<}pGZT*;QxIH19|pS~RG"
        b"UCv(5EwvLz8korLK{uCGIVh(Yi%YLDQoH2?0tB(J^(`P_mVt2=KnkO`^)$n^#iMCd7kIa`rF!!C5sUkCET&>HdaxH+EeOZS~{$!Lq$kR"
        b"iKZE{Eb3OgRO{)b<_*FuYZraAqrNcvm^7hh(()@qN(@6)a~fjPi$%-K}DMEyB(6xP@C`ea&4}4>eX$Rq0kvpP}y^o!uE&*%bpJf!*Fk1"
        b"+&c$YJecV_HCs{X*iOwR&RoH{$!M9QQh6wcQ&70tS~1&M#B6Abvns6-vyr?j>mz$Hn>;AxAOFc9W<z?>^(;!c12J0y#ZqE+P9kL6Hmwe"
        b"%Clr?HUd$$CyR9CrnC)^7tGj4`hM^BSUl#OcUX_MHSBvF*%t+l|RqiaA>!id391yBCsW0G<3TsB<9nLyTTiG0jAHqP_38RxEV=#y!*TX"
        b"a*G(f&}qLF1WylwkEtajT1_G68b%ghXof#zXvw>|M_`~H}%G^okedqnguGA+ZC{bCq0O}W$G;>Ndfm$D#3hZK5$)0AH9n4Cx5AoaI^jo"
        b"{Inm^^8MHqu~Xc3+J6LNOOYkNo@x){{T1yZXnY6ZLkdai{YA4X((XXOtg#FlJDoPD%PvkBl14z2R|j#&9t@TTb&dYM_n`S*6d|(PvL~U"
        b")Psdm2~|`WfBLxcFZY4v=deK#{xc4j9h?zS~zJ?Qm(VxKxrVl0#C`!G)B^~#h+IhXIJ(kPK4UZlU|$Ps@_<y(`u@C^{4L)hc(mzv`8|I"
        b"bzm>yknpqxv{BVvq5t6wQqf(p+5}wJMt8MfG$=DW)?Jw`T$@3q84b$W+<7jg84dc@YI|!O4K8mw8f0m1aeroxx+}r@m)SGy_^ZA<L~3^"
        b"3Rg+!txqmHKQEA=6iPnUEW2(USZ>25tt1fC9OspWigUd&FCm+s6wceoX7hn2A(K4XZsBVx2t@|V(pKW8bjYd{<EZLk5GTCT=KYEFjkv<"
        b"zf`8HFHf0MSDzD#z&(Pd1|c3fu-VhY0$&f?f;6Vc`EUJ*@o5}$xot;0pkDkOszlfz$^p7?dIKHC7hup9;{34KISlG1LJrjP_L10K1PJb"
        b"p0mQ(0|OpLuQ`ySd=g4+OQ{s=}}TEyN|B>7r9Mjs(;&nplvrh@;SHnVX3gukfr+gHmg~y52$b>2iRmlHI3|iLR}uCJT}pEJN_~YgAEGo"
        b"!(t#92ykWcmDzczar5NKU%WK{*T?Wn)R(MH<g}=btyd^^{Sd*xrVMGbVyFT%lYAn_Y#QM4|v!sCf~>|5g~iW6x44QrxTpeChhvE{Y2`7"
        b"{_nB)E_|sgAejc{#q>;>G41i{cr)@&$;D1j=#w-NtNalUc3$F_&sYUE5wzZ{F4?#F5T@|s-axDY8uA^GY@v`^ISaLR-{ER!wr_sb-yFp"
        b"KO5_cE;E1a1MHz0bVX42wr<_LrcI;m(2`m1>O9*^C2KUE%UHb4-y7POpVe`3n=9b&=&RzwV;znx@&0T%$qy!IT^HsY_!2Oc8mGtt4I{V"
        b"Cy_Z0=H^P^J@MoZ|eMx(-ru!9Ci>~)NP9jY|+6^42AxkyIenKueLcz@h93_edV3mZo#>lK74kd4P9Me)dTWH>yvg94%QRxgh}7xC_<O-"
        b"3rkov{?@1jSzI;Q&pB_g4Tf8P{d1><(gjXQQyz5wDnKDDD}1r;#X1a~I91z>8|`5c(#`9Oex2&>xzDATxE5|DAtcLroCOmtsxE)AmihP"
        b"+l}J7Y<L@Ry+9`p#Ue1C*?bn97JA$yri$;yf_Kr`sxll+0*gu(sX4kXrYH_9@4c@RJEkn1l0}y!plHXQYS=IQs`)8b?Zvn*7FZztBcMi"
        b"`7>e+k*)Id0}@9E;^_nb44(pQul{*4Z-X;Xr7eT!k*To!Cr^c&LGquS3NO!2g)e_)D(s&IoQR*8?<Kec?{yf%drYk(--kbPZ&Cpr#jz@"
        b"qV}lKDDJ~mR$SUcmmRDE4U{d$pH1B=|SnAop-^&5c9-C>hz&%<kOO0n;8RNjhC6t@(6YWK|gik8&Za<o;@9sL1Z?n#$Lor_KkU)t%2sL"
        b"}6fxntMmzI7FH%!<nZqh$?dZY!N@C_Px-inR9LBUXW+XuBtNXH}^54oZMjpQ$QJ6wyd8xud<c6ol=jV>Za20N#2%IDnWW{_B4#?}c)5f"
        b"$ipMt9-v`~PtW%*BkH<jJ6t%N*^K;`4fm5o?tX+uJ_OXKJP=0iQ~^E}eo8*ei4)X0p>7j&IluD?B!g857sja*fA2--$;sW)nghMM+vG$"
        b"P<@_)_io<I5(a)skbg|y~QUA`CPYa`6xyFytgFEc~|1sVwocuc^W6frSo>-Tk*Udc9u{;Gh@hB)vv0RpT+`*fPP-`b2>y8Q4jL-zs|GG"
        b"oiJJVAj@9Y){3q};l+m~ry8eTlyavF5Y5!O!G()@N+sO@D;HIGg^1-xazYo7m<inkBXlFWU?hje2hnl!hk6kfl=rF``2b(`qb()Xiis-"
        b"YD?0BYJS;4Wpyh8{um|rytS}fTLvQ<FUWdNhK?y!Saa{E~R*Y3r|4^NZPjvVPMLX12OrQ-N%+gUJ2d5Zx!8^mimx>$+*I#S&>w%CvH)D"
        b"@-X0f@rL}eyllXgiaeR_73ti{V!YI=zqzV0Kd4Q1!M5tETz*UA{fv<pd1y=noUoHAYItJrp*vHh~MN!&Q5#*XTe)pF5>3|pw0mW(9{E("
        b"p!2*)u_S$chX0{tSILe4%e+g#2_D<Z4lp%dRGAYBWV<-LBzcDICHa1OY)KPASY~L`&>y)J+CN@fOs^Ff+ap613dLF!Muv!AcL1MlYG-S"
        b"n$l(wrzHw!%X!ZUvP9o?m+@=MB6@xIkj$Wc~<pBeEH+7CXsDrc-v=r+wyT{9<xnTiki1VT3RpOW!<J^i^9Kxd399hvpKfv^wN$j?<tnX"
        b"X}yH3mO)MXJJJkr+^9mKWnP4gzP;*!PgNPIE;mW9&l$^yF#+VRyFm+myXf7=#vWGjltlfNX{NWEsV|2F>+OF?z?x@1(;u2a@0mG#?K<^"
        b"<jZb8Ga?+FrFga?$%~;Z%Hj5&#zsP;ySalgkCS<1}Ilj!EVwDW_I+RY-+NL~XS74!rM`x_ptcdj!`B3SR(JX-sZJZirm#q#rD?VV+y@v"
        b"3Qbm~SvT8<5-Zu{$fr+SYdhTraw(yMdMX|PJF6JmYbl8<BG5T+v+7LM6`WAGuJuCn(FjLkB<{mv^HN!j==c$ZK7+f6-e*SGD5^aJY7iH"
        b"A-8lRaz{(0zLt33Ss)psP^uLFxZE66pPkU?Lp6Sl9S}6bW?GNTAy<L<0G4&P@xp3&u<WxnfBW^tDws7GkoAEVBmZ09}uBn&_0q-QXRI{"
        b"{A#};Bfr8n3nIg?|Pk%PGVl1h>!qQ*n*bZs}m*UBKJ+r`I+y?MQmsM<lZCFHw72E%2gNiA`BI(Gv~qD&!4N*Vqx(wk*KM&OrtIO&jo6V"
        b"4j!00Vc|QU;LW|y>(Pl^FU^Wp^=)a+Q)H(}bA0=lw>z`g^zEuJ_J&8}ie0zvyGD1b7a}o0Kenrdd10_8lkD*S`+0IlM9(FCQotX}K~z?"
        b"e(k}g|??*uo=#F{#5j{L{>}vd(?lb5gwi>>wdzUBZW3LmpkCKp>N_DZN{5yK&=%q+_%7S^AdAfN_nzWhDgs|FmFV?~Nj1r{ao9kkSwUd"
        b"0W#K00|+p0Z+)6gqk;hSjqNTtA~<jfTT-^jK5yptc>EppH=6R$D!ZG8D-**k6TV(fO=bND_40R1|r!PrNZcdze@9o6d^QNM-1JUx<-4L"
        b"PXs>EkC|$W|qd_BFQm)Zg?qlAFA_BWmX#rMzvac%a`CY%rT<hP<Oh%(I19t7TN67}790<w|a<)NpOd1F}7VQRI?`z?1Is$Uc@CAV>Bw4"
        b"VsmB6FkINIuVa1F{?^dU5SaC<Sfc-jyhUHkN?#1Ry&mGagdaBJ)OTyMiBdzl-g3BP2H%~73y^8e%iNTe=Z)u>n&+M*DZ_pXL;lDCUu$Y"
        b"kn}ZBE$40PVfmSLaZRqxlVdS{BxTd$6gm=9mm^LuSI5jH?ds0r;?vZg6rH(ThM?VI1_5k3Tdlz}39gv0-fW-e#^h?O{`iLO-jTe^Fn;0"
        b"6c!u9Og+?=B__d<Eqio*w!LI9SnZFh-8SqF(DB&Ba1`kdol;EV(7jDPdF^Yw{&t4En?mIUV3P(4R0i7CuUtK&VjcnmL2H+M@j}w<y0ck"
        b"8jJXwDl!`N^(u(9OqVLyTn$!!%>T672-lhxt~iI1W~v{y?*>nGqX4sekH|5qW+0~se0Z}e696iK81QaK5!=ro&pd{X|@gyIS3PS9<{7X"
        b"1}+KoVdj*wa@Pimqn}1kG>V2`!eM()=I;k}L?}H03rE>^PEuR$3H7zZjBC3;*qd6va4m#=Pq4HeUgB>!rM+5#^6E2^;b50lZA15WUYxq"
        b"h%!P^tW-}Z#5CkP8n{oT@$m>sl7ST0)ZSchlWLkX$qog!343m^QxKfH@r1!A5Sw{2RH2~%ShtNOAclv-!974&*OBLL@&({KFyui*sD|A"
        b"L#dAH^wZoKb>#Wtgo!sy8g{2SpMu~t$IG8aj_@)n|1Ot6z-!NPAqP#)fPR)+t~kq`J#IXl<+4*0@8eyOl)f!S51cytYREFvn=bS`#s<$"
        b"+vFr)!=6>O`MNfe~=1Sn`V=XWEv$u&gbr(F5AqC*QA|kRngF=U@DV|J^bi+t#`<2mj#RkUWBzOxZ6z=OQ7jkxG0#j9IB*mOCKpRX^!H?"
        b"54Nou2@d!VU!P7HM4=^h9rzzrY4@pO|-Vy+KnF@9p*K1~M*JKk9<qpf_W5=A!C;^<>}03vUDB-<m~Cp(o!>#h&dv2i;I4;4_Ir~sv_Hy"
        b"3y>8Z-#9pXgD_2^^kVHA6_O6u#2nfeTie?V{e3?Rzm_$%$A9v3EfsFcyXsEH&ch)LGi6b;A-89WFu7HA;l8mdb#};RCXR?U383K{-97F"
        b"+8C>Bi+IhUKyW~=#v66(&r@HP#*S(Z3@awqeX>0#RL9L{ryYS-#@jc`l@Pc(6*7f=J;bG5?bx5Rrz+&PQEGzKt^Iw9sf*BwF^%7wiy-y"
        b">Llgsf?`O_$V_8JC9l_0f=io(1v=6LT8QfTtu`2|oe}*dVPm2x>3Bfnr3tBQCA_B6b}Kow{Lv-`@*0~-`<kb*r)Kn|hZ{L1l;)W5q8r0"
        b"UT2P~H13o%JW_A&~1*l?BS`co0E26652r!sAnx)?N6Rzf*$Cr)o0}?P6HyZzjJiV^Tv7Ui6vKF=aYI{v?F@aY0usW`R>@jtdo~7wV6~+"
        b"pQx9T{n&lmk!>D(4s|5@)vb7qKXvc!vy(_m|s{C!w=7+XEmZKo@$AXLPV5UputEJ|KZYQ1Cb&h}l(99!Oyhw?#PxPAKgdA)n!Wo$kRxw"
        b"tX}D14DvxUmE}ZMEtP&5n`xYmiNTkMyAPlK0iOZcu;3z+e0GsO=dM8}u;JB1v6RJXAw$P#7#-tdCPce(Wq&=zkB0Px-c}>p*onB=gV!9"
        b"M*Syv6sKbe*3mZJjArfp=^==Ju6|8)_C1ad4H+}?i!3Z9-mlDnszn}kj`%S#(UTC;Z1wuH|`^-1i^da?+be3G+v{F<j-FvuG8(1S)s$2"
        b"=V;s3qzH$v#;!Q_uSNy{-^{yq%y~fh{sCO?`d8q3@6VBoC3OgAJmWqH<BeDAdvc=8AGN_CAd!4XPE3&xaYs(%J-FCrvMt#J_!tHq6KPw"
        b"Ad+G&=psY~gt8!2KUP6TH4sKyp2)x@<e#tS~nyh%;OE!kgrAaZ|3-?27Mj1@2I7X5ukoLbM-nh$T!d~!Q`bW*IUg9|5W!S0a4uA@e9c$"
        b"m+ux1k469e8%gZAL9?<Z}m=72rIHftMkd5{A}CE4;X$^nx(>#8|mfS-muQ4`Aa{;Cxa`p@Qo1%=)1pcFxJpHCoV>RvmIK+veVg2Nqk^e"
        b"2i@7*#csa`gGL1GA<BqdS$-x{_#!pPvBb2se&L@)a6#O*-Wwimx1$;w8A=g)i%U3mxfdZAK6gE{6VN@SluM^j`r+FoLov|7Xfk-loqeR"
        b"n&+8ZQ1$wiRC}zQ&Ry|R2R3lfq4&nrPiypLJ^KFD-=s86pK}g9?J3{0~T>Cet^s*d<T0^gughQNk^-#^KXZB{`HsZ{P5&$#eV%W6}v3*"
        b"S<X^P0*~jR7|<_Zp{pTG3(N?ZSY<x+W)w!U`rQxhuVH${nK^oiX;59w=41Z`G@P)IneJVxfjuQ(gL;D;WO^1}35B+jFJO-UR~n29Y}ed"
        b"iyh9!{(rBIxxz;ootM2Zpm5W@35+Voj1yYwq48lwe4Gl(<M5$aPVSq26t2P)Z0#*K&Sb<xyh~NZ@#tV9bQB2LrK_pK#7>N?*A3g7G>|`"
        b"F$-Wr)oyrMACHd`J?OG{NkCr{owD9nQ~cbql<aNBu5r>|X`fDI!8g=Dqlqg;b^tXM8MZUc1*rLHboJP4+dHe45Ngy)&P`=i@BCwSdlU_"
        b"v(zU|wA}BM(3iFB!4gFQiU5qAhjO$Zbp?fw9^s(Nu?~tlO<5e%*?U`_!M0D-0VIZXe<RK^cR(*Nc6VSi%P!Y*+PZCJiH_<wi$ZHq#=NE"
        b"|0XX7c+LI9fn!4_obl(7v7J#VnWrqh6~n4X0wdUxE@72YY*&3jJ*Q8=?uuwTjq7kQm;v|LZck`0Ext+l-u+eYCf^ezN98S2AN3GhE7wb"
        b"XMBJx2dTWj#+165WhFzeDHJ@@x2NX5xln;vk@%#~0^1#K3WhoCj4hDe9GF{n-Xf1AQ70q2&n{Qh$I;9CcD=-kT#aZK{TTL$7_za+C$?P"
        b"7I}3;joC3^M$_i(-Ot?a8;Y(L^;Oy$!)4<sv+b?nHa^8J92OgA|#Ay1@eI6r%dt;ocaemeVkCQ$#*Xb)qJfVBQ3eCPWvq6?6vLjqW9?w"
        b"tX{%)+JLAHCykllV34gq&4jX0x?MiiwiT-2(|ZGgN#c^S}sd62*y#X>hF)UM_&np|sr;-0f`h8o~ZU+oHA9z|Zt2mJ3RLWXaAc?4S7Dw"
        b"!Y6N$iK~<QtV3)eZBDg*AE0DX0DE49qiGHAh}F>YN=F$c6OwF~f*F=`o6&1T{Vx3u8@u(L9@JAD^cG1@@ocP91Wo&=r-fSXPvqj^Nna+"
        b"h)RLHp=q7n369f`1yoExUkYrT#*uDdYsTw6+9x(^t3xl*qx$yHEYANa5)uiGa7QA))wT9#mv#?PZ#iKK0aI2(1fNow0JyrDfF#!y*Y#h"
        b"ZTD)8JpsQAsxlnVTqcI6buwj@Q<Hs;xhvq3Js(aY!-4<iR1)p3aY%@E*K9k-kN<s>N#yjg=&DJ@8HtL<{w_hUFl}{P(KJ5t6ANM}I1EY"
        b"$-G@|-6&(PHzKeOvlL};P7D75$QBCJvsHEb8;B@;Cv%cLd*VW=LRCOXA(82LNtNdT1FAIN}k5KdO<UUPo4c$KVJ|0_l^ZU!)@pTRIOT9"
        b"Uz`_1(>A$7+zIYkDtnu9Rvea;co(f-Ct?_^g&Q3*xb=xcmu_jh;u?j-*7Tawl1hIcaecF>b#1DUCfxjJU!Q+;l<2s5%~obt{`_<;x3vV"
        b"E`c^Pp>IqOVjP6Si%|wwuMb+<GNde8nH|woVbvdnhS}ecoxdw9kBgzqBnsqmPosILS--;4*&D_a)Fc-AeG0{h|Qc*Xh4o@odj123G1vW"
        b"DqM}6(b%w;Rv{0Y==32q$N~GJ;^7wi><JppFhG6vX)};ACE;xe*ce<KX;-|6l>qnF}J`bIl(hisN@|}2x-1yOZ93&-|QMgvgIBwZ0w@f"
        b"+124`RI&~x&drjHh36^@&%c=`MF3Kt8!J3KjwKeaGO^LyaZ!tk-GrES{KSC(+C#m{D>Ox;5`nq#e;WC?k1fCueT;A$K`{!3R0e-;A0Fk"
        b"j^g;3)qGe9=I2m+Uha#NkH0p7>!)UI-`dYug%PnvutK&}N7TPz)1B}dX4acnPGmxU~w<II?qVKH;ndJT*0ME=uL47`ZktDfF*$?L_yGF"
        b"U6Iy<u`joB;uwn*d!1mu@LE-mli<Ez_r-Xu(AH_*^wT@%t_HQ`m}5j{<7BoHR{s5$Kw9_JAra8IJoT$D>|_AZ)zp6sw4hvAmai{%3gXI"
        b"Day>f7UEVLTN6{PFWmadgYB4T(UN+EwBYxEuQy4EM0DnsExz6bqCr1_DNqOUR|L)AGo{I3^rJHq}lDM^O|?Fx77Tf+&h!JW0u5MNTF(G"
        b"4(wGTEK<H__pYxQiv+Sb8;uvpg%5utR~(%IJ&kU%o>&IbRwa!(0dR}<Q|2uaM6G&;fPA=%y)sK>v&*LUJLr-l1rnGpJ5(^hIkQLQE<so"
        b"4or~0ddVH!Z+gm22$U5sn@ErWgcPI%Ti=d>kn$@>VmX=)&b@hz@JW6Y0C3w!WCHDTI*le`OP2iEsiIT$h!XuNhNkwdLtnSHPO$Y?nbLY"
        b"Tz#!=x(4HxFm8jA48$SJS0G}2S?;}zHihoEL=KYbfOGBUo-)jc<N{cn-D{-l~UYb(zmrgU=ZD52zaef^k+V{JL_uobQ)mMiW@v(L89?;"
        b"hZ_loVzRm#!uy0i>;rn7+)6*7Qz(G7CiDiBdo6?6&(A1r}u^hY?}(2O(30-B~I#|LCWa0x%rDW2BQ0xBJZfaTqrta(U$0n=3utaceiS8"
        b"<UwkvAc_We8+ghoBe~k@48S)Krf$hENcwsK?gv&N3o$Mi?VDM846;MKtVwD=aE>PWK;%DEB(u)fnW>7UbS1c7b+zlS75OuU?B<b{qVj&"
        b"HYJKM(`<-CT)e-5t`)f-W2SvQ7OeKnO4#c$(TQ;YKLb#L6R{|G>kObBa$SMZAS0<H^Rb?IDl3tIjiw1v#Qr38;rF^M)}A?*OT(L$L5#5"
        b"If3UIotm|{g(|70jau(`LQMlDnG!;spT$7MkB+&&+n<?_r!2e8)(5xL=B=|g-}J;HLP>(P3ykurLahXeh)irp>^&ID(wI%et&<@>^&rP"
        b"@p5rz9(l|Ilg<z@gl!I*_DNZG6DyINWQc!Ht0~4eaVckmlgnfr!sZcqgBB^9YB*#hN`O7ou8%A1Mot8|(1`UOk5nw3R0>M)}b80N+MYV"
        b"{`8_y)y_AqccVo#^VTrDkzk=M`&RP9GRy*7*K`B_NrKJrKDW_<CVTP9HLn>~=hspvs$zjSkIXER9H@w}A>EcPeeJx&}LH@!rW@W4k$?O"
        b"Iny;7k+Gu@vBxEn}73#MX(FNG`r8scGG1&yL<{7>=N37pa3eui#buF=n#5(-duM<mKn(f7k7BW$nsvo+c*Mb}Y@zTE1};|8<%=9klwwy"
        b"!}v-N+zSjRDb9tCU!FN_(#JNKkO-YT)DHx23(vCsO?p$9MMFc)KD0emS~$&FZGl0&D|?F{L7!Sl0D=K0`~8i1L<q-IRgQQ{a@xb=y9KO"
        b"_&DbCA?xtV<8uH*!eO#OG8rIQByUT`qHN$BJL-BEaPF54-uLFInOsm?RZ@qxmvk`Gdpyy*y~}ObPW8sg_wK~n+0l3RliXGhMts$)Ct$R"
        b"nWWL06oEw|?t!XyggE;5iuiq9M5L#1mdqwg|atKU6stFg0I$BkDIQWKW7{V@d^Oh!pXFX8oqI&D3A=(V^5u*nGEP=N)YT{P&bfl{TqFF"
        b"jai33#m$D$itnpDIS=`IbLm6U%lsfy13rARJkSt5NXNiFQb!>qZJe7VM!0hc3hOK2M~I70s)TNci%$;{QaI*TxwPmgbZjvax|yd?q?JA"
        b"yiPB{zf!xyYwt=m=95OaF4_z9QRbJ$jop+}zX;2JMG1344=&8%*NM=YE;vLHAF%b0*~KZR=2pC~Fq8yVtMv%e1wKq64-!5a^@Dl)@OI#"
        b"+Yn_l`6!dFV6tELoSoRxG#Dd*a}x+=zdk&ul#>osXvM(i_{B`I^U0IJ{AoHnLJnr3(ief30U|hyrwxwO7x{l7SU+xk=o0@o_IxBn&}%^"
        b"%6g6#q*L1%pUtCC=?UqklPn{oKbqiwoM%Hgt`Cschf=(Iv~;`sHCorV`_v5tGIW^D3}Y9Yusz4aTjGR#!1o`okzX|vVV+4YI#1e3p5sY"
        b"&tJyoz<Jz7s?=4;f^zBOk3kfIIa}2i{H0-DmscjY3tWmBt+?r%xp^L6G)Aa`-9}tFz3=Ypy*9?xi<~ET1!RKqoG1+Dn-pw`>Im;m9iS-"
        b"M;0dN#6^9>(6??xbsDg9&U{bAWg;x7qz1{^Xe{rQt%&VSblh|B?doa2q%2)#%1c52$qto#Daf|e*~96v%tv^-F%h+JN0N{Bi;qC=Iezw"
        b"USB#5I`$L~Zw!HT8}DfxtGbp~898+G(Or;l#_d>dgg6vrD9Q6)@GiBWF_EzeXR%@~CC6QvVD`Q47>rP!Ts7a60(G;txg%mdkf})Fmj#G"
        b">;mP2v~i&t&#7tqb5%GN^>Y5!F4!6oklslohpKpfBQwSS{25-AnUJE@@cB|O(weZj69j6W)FeVeIL=OEG3F@h6!&nNDReeSy(ukAHX9P"
        b"2~zyQob7v{^V>wu5}U+b1J_en$!h)LD?Q6{D!CwE@t2#8pQg^)->>|b8yd~K4em2~Q}SjtF4p+FSy<k^yjQ#>NdnAcctcftI)%NXoCG)"
        b"y9gffYq}@X!<L##lci-RD%&5kv(pME@hIHRL&MNQ}s}9^ARArWVZ<d&<Cs5yQ80#+uU8%+L)D2ZJj@8aCIS;zKZ2!`Vi`K*Wv8-5oREu"
        b"h9`IDtRf+Luy&#!szUv?dw4;SloZ4MH0*Xc39!b}T5rK&<@gR}i!rhrK_BxgSmP{pA?ADh1v&U-8+na0@3L2X=;W$Va@n-V?r*(EdXtN"
        b"GnI9I$XVJNylnFG}>Vq!9GuQOihi+Mf5Ie<?r)7=n`rnBskrn}zBRd_9;V+h=_*US1!yUNt-RF4j#lLv$8KX^-<my}HvtKg@p9u4&}-)"
        b"6UT415CfXdoqw_eT!d0ShgI!mnW`gOKXS{tS(q@dv6{5nZCx~E5!;SI+DnBeS~FS*IkGv81eeHMpnY_MD1_;cnh_PAZ^CGJ<?Et+mmXH"
        b"l6M;0QZWKgfuvJ<No{=Xbol<`P0<OlP(H*8HCAlC(VAWf4XCnPU@nJr+i;+{c{>gk25+>TMlNu-)uC8RSq*2XJbHK~HM@)nE6G_@(v|T"
        b"2U6vA`y5RxZ-evDZMiT~AMIM6Pc~ucWmdHuXmMo-g8Vica;xvI%rhz_h)|`fAw-ZbM6XBf3(#F^wj9xJ%o#)2LEK3Z}5-sChVr?;SBVW"
        b">MH@cqScxb<{{_(2Kl4_i1V1rw2A5TW*ERz$KK(9}?`)95*lFzivC>_lTAMik8S5tsh&Fe7A)dR+rLy})9q4<?TiN%gmr>L$v2qeY=7g"
        b"=HyNUXA#R55qgQoc?}ATpq@<%2+Co}FY&{1`4Tfy6D0`7w&n%PnhCWN{J~8fL6Up~ykUupKOz3zi$&XomfbF0!mZN~4V-0%BnFHmlKYv"
        b"fSkcn}?<rWie;SNhM15<E^VrrT_y$q#ajCJD`1BMW?WY0^UOD=#SITV!OizJqTr;1dgnG9U-_s>%Zpl#y~gi*mSw%{L&G3)J{8Te}2)H"
        b"W_x~-7l@1xoVrZBrpK=RD`99)%JO0u8xif7@(|^_vlU>J=iZJawLMO^Bgx283mxq%WbepVXyQjD{<K&k{DX8ed|xDl^Z71s9Sux@bnPr"
        b"~?JOMfLv8hgmF1b%Kjsh|;d~7TaUNow$b2MB*1`=AWirvvY2+;m{gk~S%lKwHxflEjTM<a%)AhTIwT~3=GVC#BFW)(RVdERGKGz@s**^"
        b"YCyKOgV*ep-|e@(Q(WN)F!Q#VN>cy{8CXB7X<Xu}65FkEs1@wqJr_nH8~x-1vi(nrJ3gD9A}sZge134<Sf;$vv`U}l^cheXqZxeNj>-y"
        b"YE~VkZ$_57!qQukP0ut(o`Iu~05UI(7{mscVoT=Mtr39FS=gfG8ciUQuEFZQ(hPj$MJ{yZou_oWp2vla5t;KitaUn6ZH4lX@W{K@akf5"
        b"q#>7>@m3jQ6}(3F4}@`h~rmzR-cVDs3=GTrBcO317iNrBRWYEiy*`1F8I6ugRJH-@p#eCvwW<nU}v|FoSP30ylX#lXERcsNX_+tfXJ~T"
        b"%3j+M5S=BZT0R<8%#c3e(E#b7=XC`7LtpEogCV3fdK?%gVQGzHuX+IM6ju|*m)QQ{Qk`v($2OlwBpTUp)}=j9nUm<q`X0BPcZ@Pb%qv4"
        b"HSOoPju)0MM(9rV|VF(imSm!<#aSSWy1%`kjAKkdgP$9t{xOY{w_Q3V3wXHul5xBrXu!vcnU<P}jm0z;D2?v4BBjOIcG~ZX2_)qb@8nH"
        b"k+vrK#8=}g{-=J9cy5CB<xKVTPdWqx3i)yoE<FBff%gxN-s90@ISMDO6ys#wFj!Yf2JOp}u&6w)-Q0IFEx$6SeqX#I;45lh*hj~_w73#"
        b"#v&Fg;(6`&Dty=ZIzg%qr_ChUor!{QFTB8Y?MjK!lBQl9NAgl)(fkw+iB*gf;-a)8~AZwdJdf`j;yrKpxc1tgSwK8~T)GfItN<MPTQ=t"
        b"CDGabUO=;oryzy=B0BZcpG};J#m%H0|3_ERlZD$M-xjC&3}B+-rXP(%DYiS{JUs;i{>oU#I*u+l!SB?YvPO7#4zaHOL&{Iz`JEl0jBMa"
        b"xUYTuwZyMv>O0?~tfuaSGFSE(yN4sjCa{RQCKF}RYzN0!&mA#v+p6v$?A2>T1y%b6OW~DpeT7Q>Gh^uC-5^VCc=C``a7>kA4H$1B>rc;"
        b"}<gtDUz-KDxr+HK{)svm5AA5rT)db*uQdy4l_#`C<c`?UOmS8iH>&bd;ucDN}kX!^Rydk}*4dtw)&GQwB;i+}{y(ww)$M)-Q+pqpuFmp"
        b")<PCub5?45qwV#|qV(s2r;P0md#$;!Njv`LD>w~J;Wx1`NCBW;ol<!v=K9=s7w+FWiiVVmmWNZP!I+%=@lHzRFUUYDdGm33fG+N8Z#%Z"
        b"H=DDn5LjBlEYf18UEH+R4GX(TIWTgHF~}1TRACpl{KDMD7<#MH5hKP?4vX(Pp`K<9N6W+i^S~ZRXCC6Uaaa;Wi}lVW@0KUeVnNEMwm6G"
        b"7=w-9)fr*blx8Ja~&@rx<ZL)$+@5Xz`KZ!$g>|LY1&RJHiF@yKKojW%-T+*fk)n7#_@v-(ZXetO>bnJ&slvynaj;W!_;Z8KcGS1HpZj#"
        b"8jo~!uh|}X>E{`(EiMlF+2b;(ny+|vzCFO6mrLGD9~lsCJDQb$73CjcWN5BAhSB?1&UTU8SbSn*5pxAsP4cTSLL_PqzjS2Lli#YRkO)J"
        b"+Sm(40Qx+fv$LVahR+0s3OwB(Nm6XuJL|C`#$j)P=WOcFI7N1w?JA~NKFNH7<v=p~hY1>q5YU^DjNl{LNZ4KP(Y3|?~ND*cn*$#?ZRVm"
        b"dD1SWE&bd+(Ni^U@9^aX+ln^&K<dL7--)i-LL=FmsV*p9-yxGb1OA)XFF4kpC{nGO=@q(y}sCzdG`h-T!N_ULTm(bwt_Mh+Y`#s`@_`Z"
        b"$Ss8zAGV@nIm|PC1Clo+!$L1l{*3+0>cNQhobh&dQM`o38)y$SNi$p1cAxAmHaDOz;;G&mAOK!pn$&FocP7q?b#}MIIia(uC7``59>)@"
        b"LxHal@*~AOL08WNn0}8RnL15{Cv%}L>euQ&!`7rR*qAfB=God(}LPUnhU}W8fT4f@OOBkHUaNilMQXI$NAsp{S6$JKH2GSN2k45+TS6a"
        b"cKy?I+Vh{L(_-h`O0FgaW(P-HqmY4Ge}gF|o(AA)2nLU{MpkBtoo0OmzWax$c4&ddntfjtuGrN`UW{G!UIe%}Rn-GZA#|f1b#%!RbZ=_"
        b"}$_#_1^j_h#XVo&t^sZO+&8R%h49O6+h1gE<(JE@TX-v%gwiQ|RO(U&H6h&7XcL%v=vTY*c3%r34ynEsx{-lK6Sinb#ImH}yU>7}~?P-"
        b"|AWK-aB1=zXW4b;EeZAY{p4ddL*&prq{hM%*Uo>A+M_lH{;-$Id{kU|JoF%sG2tLUjKEw05BjKk83EW9~cy2kEmOhDdKQz>f{n8mrk=*"
        b"ipY_UP!ie4n_<%i0#SCTjX4432s9mW!?!(dymzW1BF{X%so{(|WPL_Z%1@ERSn2uVL$&xcLN$dRT(#lBm3h(40LQl<jCRa|T{Nwm8P^?"
        b"a2voIfgPy^r<YT+AnWUDc3h`hd(%_RDB4t!gxv%b3@XOx@LoO=}C?8ex`r>xV3q(sKK&kB%JFW@p-*!^tQMltq<4;G`Xq1T%rhtshQbb"
        b"h*mogt8ea=2JI06`~Y+J>?LIs3;!kyZ{*5|ux{Vfkvs%G2}oTxc!XmSkNjbDF~&d=;BeJ(&~^3bV*US!E|zJLL>IGu+AXPU%Eu(PIy~k"
        b"syqK@)V=v*p%Oah$bv1$k+}S1rc*33iu06IpclPb?aA!NTMAO}{S#-(%`vZq|^ILm|w*BxKhc-SHdAD@GZ?B9+6BH^}<=)}uW<elbWyI"
        b"XRy*X_a>{L{zXO5lir(FepZs<bm;1G;)v9LHQe&~)wbEO|=dnDYiBiSZFCHNd^rdK@Haa4=c8?CwZQcRqFH_X(G%*Whevkcy?QOl)WmP"
        b"Y%dX6okk=V0xLzb2&N>$M?OCz^@WKebA!2IAhyg7(d#a<@{U8ojzVn6>X7NXh;+h&urTMrLWwcd?ePYWVnX|LuR1EhUH04H>lwao2=b;"
        b"+dt=QDPS7*$6eS0|z2?k}&Ax_?nVtG7bS=ydLvZTaEFZC34#=vMZyHnsp}oVL+}@NO8^)NJk#3bIwuCHvOjUKYK);FHi>%-A9@6tJZtx"
        b"1NbnQOSj7h@L~Mf+wvTIICI2hII6|HsHIzy4#nQz>qO(fOo_Q-{UD__jU;L}sR1MatMgrO*<^N|M;UCUlMniLIOlXU%qjHSPy4}w?;sU"
        b"IEqv;V(vL4oxULi_JER)wKovJn5@xLz@iT{^cnDfGS3*+LhnD$oRv>fv|Kq12yp#?&egCWf@Da%@Omf&!9@PT~kHf{TZjyp%ISA-9sze"
        b"$+z>392Hjf8=mvNKRJg0pwCU-vv{Iyls-TD{RUc`-2Oc%*o1Q*F-?$~HAQt*`ucej@~kD9TVb{xxaM#4d2NcdQ-KDn(BZl1E<hq)t2K-"
        b"pC`YB0JlcczDnnyJVoslhTQ`^3%CG<nPg?-Ki#36|B+AG~p3%=h44Q&miK>-NR}0X7r)KiU@7C(@fJ4Ld_IEk=wSOqh0nnG8_j%q$|^k"
        b"Db6mKOd3AEK`eY+c%x@#wTN6J)!6C41G0X$A>f$N@qoD`4ZB|oQcN1#)}*a7E4HnEiB88QksNxcB{rK2?^<In__~5bRLc@DoMLsy}J<-"
        b"(zzp$6)KHIb-<PVI@kXBH~XLZR*z_1$9QI{N`fIKrh$e%zRpS(RS^q9i#ZGh9RUT+oG5{4TS|H@qJ>Uze)Mr0eUFu(@Q&c<`4Fe)TDjL"
        b"A`#u+QL+z<xlq273KMtn*`)c{utS~RUm+2x`(Q_^0fvqn+D3Y}mpm8H-;AxFa=iccI$%n{dG;sTM8YUO##^(6zVx_8BT){c4Ll6wwtOx"
        b"VeHTDoreQ>z3DtLFOTCW#N-PP%<$l03H;Axz7?QxFP`Mz^t9hmQ^IE;fwm-wh@Ijh<7`dRU#7I-~2bGH)(_tsIf6FgI(z#tzik}P4OOo"
        b"IXLj*AVU54M!WNNikO+srw8Dt-4d+D*5I?yZ-P?i+7gb3y8|*j+iTuH<FCFQ+xKnpH?yzmm3`R?D_vm6ehCaXF0+`hnvG5m@*5m=Qw_&"
        b"~BKK^x9*@y?#QaVSeGo^Wtzh(2(UWgT~#jeDAL7s<t#N%w^Pa(J`0jmK6V0L6y?KArI!*PtCvo3MnC*oo1PMnq*Nli!6JcwYaP_d)7cy"
        b"-n?ICx;^>ll^=lbbKo)UC~zgqfHwHmAm#qpd4#=!ztV&Zds_^bV?_oKJrESeCPC?U{D#k#Q9*?v`CRAIeLtZa@I)Mr(I%iAo9*x^X9Vu"
        b"q06i=d=55uV3Qq0}x9EEDop5Ti8U#4B**#?!w9f#4t1~|d15zXrP!df>TCj^V*LY1Ua_Xm8<q4UGh)<S3Rz{6aj&Eerjhj#J?HiH4C!I"
        b"p`%qnE`XHy0Uj5%PVLT}k5I96N3EbAF9yLlJ`62a1YUzj_G>)|0`-P`wST3uFWtV_2Q8jKOeDD8)Qo}<)ddP3x(GQi+^oQJyYVG!K^^L"
        b"ePAn!_v|5>cG5`bs$u6)&0%f_T-k%l^}Os0KA+<B?wJinC$)y9l8MrZBQ(227)Yg!t$114=#dM@ayE@iRy^U!(%shxrApq41|g9k&|B>"
        b"7bXx1i5)sX|=v#Ss+KgU%15(0SX*rId|<V8oRwbn@_o!n=vX(Nv)iiW>5BlL*@v#^z~vic#?eS%I1cR>@;qdQvp=EK|xEfB-l(P71u`7"
        b"8!PhOGzUkGdO<)<WGBHiL_Cc62X`l}&(_jr0qv$7o0=b^dCkh9d40_JArPV71VgTtqX$~O-~|Rg1%q>GMR;<&zv#iYZ;1&Exz0Z8l0so"
        b"XPTv!7Ip4<D;|k%q?H%cv{GNXA^{(0Zau1CP*~)Z1l+OZ{bwH>l8FoUwbfpilc?iZPRit>^|04x-3qiL~O?UT82$CqFv)LBGm!7)a6*|"
        b"knry7*-$MQJ#BbuK~Y9(h3TII$T{A|~NSOFf@EohP|T$`V)i~&jN-IXJMV8A%j8Ks}A8Z`9qP`fd}3ZZGEo2`!3&jJ-80dhKLC=1$?*`"
        b"l|<fR22`Mux1*mJeAvN=UMQL?2k$mipu%LOJnw!w8D1Hs=}^NBPRU<o_lmUK33s{n36~)@xV+bosa3DhZpVFO^2933@C<%@)>NS8H#74"
        b"MeHT{_B)1Cg9}CPm!j|{Nrk}K7{Pi1YtXuca!ckctq;4vMqGARBww~&fdWEc>0YHyK1Mk4)~h|p{+Q>NhktM)KZBbPqxi<BD`%4_r0k`"
        b"w!c~BLV*XaXk%sjb1Zz7P|lQs6ojdfna3Tkwd)_AVt?GvMinYt9SOllaWW_+gdWrFnB)7VO7UfkVwxv<>;LtgZnkdx8YXqI5ni-eFo%t"
        b"9LNQs;cd1L;gGj}j4s!^7iyo)ukv18p7WS&cL++BFb^LkZdDmICah|Km%Nyihebpw)wtbFh9_YtttI~FPRGPD8#$|{g*K0Fc21A0*=eb"
        b"bkpgF@iQ+I~zUIJKQxc1B4)<EM^omeqHxd?y=Rz&&~C(A>V#Hx0(|BkWiU2-4dr=-0l?#6dxBx&7OPz3Bl_;!h+4QS`cOop@>cqf%)jz"
        b";%cPPu$$SU<9vudcyw60e@MnXmBj{OvY#MG-FlVw-uRFJqyY_V6C-ja?Q9vIzTzG`G&4Q0{6{`b698_QFZvV?PdztgSTeUC?lh;NFvG6"
        b"mx%#kp}}4^<HOz$I|lF8Bd4R@Sj9XyzjM7B<51B#b*b=#qNAR5fKl3e6~5teR&!GU#xM{L&5v#TtxbY&(97GNJMn+Mg%$l;`mCas<G`$"
        b">WZMC1LJ?le-;V$&*U?<^Pjf9ST&{N>a!p+Di@$RT?2w+<K?D7-qh))LQ39zhK_oqHsWA+u$<BV4KusN9qea)&W?T=kpnHbQz2V+c_Pk"
        b"|^3X(aMR<KR{LMB_xqhxT`TtTn;%DfOLYVfUrx7TJ#in6G$ftTaW<qG<?)EO!zxf#Q6(&>h#9lj#Z2Gvi3Kmc%H>xboQ=2r9d*;4sqot"
        b"DNSbZK|O$2cMMTdpeJ`eA}ef*A)Q1?}x979SEJtF&vK#VDR!JX4>9k<7>_Ag_5x@{L(e36H9u{O1{Jx|?{bZ#DS`AyS#1YDv2m*AfvOq"
        b"0{YnovxWfDRUA=#BbuyTfrpn~DimAHYX;OBrL>n=RvL!&si!G^DOAU1!v%21xZmMK9|pw*H$IhgbE0V}<>yfNJ%C-_!&Cj?egg!5AsY9"
        b"LYT3@<Yq+F%LK`48)ybs%z^3w;q7aYk~)Sy(&<y+<Cxn<^fl+G0mg2;TYW&>kW@ds9s8qyP_aAk1@_DsDiuVW*+c{kfWi9(F2Y%))Om$"
        b"jts-$N>t^zMz#xx{FvKs@-0qi!GN3O{+I<uk6ZPPIgp;SIJ&)mvHYAIb&p*yOx@1q{+NV)W@1^;Ddbz;qCR+o;k{|`G^C{Cl`}9I^wl5"
        b"iO>eq4)ynMYlhxYM<aMS?UY?h>A*BQ-m8{bBH04qMTs5XZ+=Xg}Km=^z=<&L&aaH(+kHz$iYb$w=VL9Q@6-`XvMSH57=in<mx9^vuTu*"
        b"sib3NB)RCyEyeR<aqps{P(WL2tWK8IZH)I3<D&f;705LL<9ly+AJ60LBnb&5%&U!G|%V_VbbW;|9wU%6VGrQ}8eHAUYP*<1B~=Tix{Da"
        b"H3{Rw(ot9a2TdL@`3$j9*a9GeNd!W@bJ}G!<m#QKBi4!0CUIwX+|svuB&<pldQowX0ohG%hJhQ(M-3u3Cokw2N%ReXjPAVI;UMt~JjDo"
        b"bf&w90xt=5Ob4oBt*Q<Tgms{<+X*HT(`q0-RnTRFn^)kD~T3G$ncqN%t*B<76q|Y$h~xSE^NDfBF6kE!rbtA_hO*+PDJ-QQkq)r8$R^j"
        b"u&+T3&)W09UCh|&4*eXvXOEB8w$o~xH}!4kT3>>O?0P*u18A^9D$S{5R2Uari}saMk7lf&+xuLGh+r2PTRJiK$EsC#JmKpr3$xW*z!VA"
        b"5lB9HL3I$XWA3puCJyV&#n)}$FbJlJbn}`NB>}jO-4>|W_<3l*1elA4Xcqv^VBF6}5CO`zpgQ(RX8gp-#f69HkCviW5(9+<Nse>1M1Gj"
        b"6#Hk(9N(N9A&+5mO1j96Daq3>_%!DVvH<C(AR+WQMlxO*!<savrAYAU>0FM0Y>L&%Q0aL;mp@fapgFraLO|6Tr9=`ahf8G$IWxnxfBi^"
        b"795e74&oJrP;E_7R?VkJ~QBzhhRrN0-nYqz1*R>dC8te8-w!)K0A=-;Rr*oV#K<7A2H&bS=@CCN<ZYTA{ZGGjCwyeug6c%iUtMU3~Zc9"
        b"BqKDdeQwl$U!%wnE1U1>bDMq<!ZTre7EuD2o)IeLJ)Su|3P`qVmr8cRz{Z8J5?D;?j#@Nww-e;7ctl1PPN?5eP5aJszRu5+pEJURhHd?"
        b"$yOFfIp-0PQBbvT@~v?zh(7ziB#_|bNr2whtfbFk_2PiA83V|aEx13aa$@AOT~voNv<h7yYUZ&U138#3-(N9aKI^pnJAIW>%|1@fJ$Sw"
        b"E=jcXesdR_pMf+u4nfWYQ3yBMxTH^C*Ss>$GO}V0UeW^_|>;A0V^(1tPl<9KuVpp;II8{zYkynDk`OtCu7F-1j*hevAPvHd<r;d6Bp=&"
        b"D2<ax%!`?QV2PVj$W(>4?XPbp~rxx<D|BU<L0qW<LAiO&{B-HgcWz8qGVjx_)01RKFB@Sv}~?Za0nu~snaQrU&j=;@cgisg`2g*$vz;u"
        b"``7TuQmEJli|b46qO(HzsB<i%@e1bm*y1Fm~Z>+|O$bwXIpMgL=pT&a1gf3xn^2ZI_{Gi01y}U(UTZ2iU(|>U~JByqLE<=2g0oPm>t4e"
        b"8Ql~ScD)2jO;4$V`ac?wUr0H(Qo!542PlrA2<xzczY!1rEFYZ;4tF7@<@`v7o4s>$rSHk@3ZwN;U?Eua;klXYI%zv+z)&=K#`<|Yz=^G"
        b"63ZV2NdCAZawtNPE*nnmyZRn@A5&p2+mVpWFxl2}XR=*(yZf=ncFMKoTzIaXDvzAt8<a=u6UrlcfitA9Um=5Ug-3*C)P=YRz<sAY(izo"
        b"Biy%tz;|#xFv)KCb`T-v9SrVJ>Im_b#_e1Nn<4u-8u7~b>|GnDAN?&SD=8Qrv$j+xq-{rQlxwLklE)j)JVt`wt)=VeF?08sj0{GlY>+f"
        b"8rQ@|q=FsQM>EYcfj6mRt4`&ND5*ltKP3i(el5Z~zkl7YArFlT^Ka3%3NP+$2fEK3N#IVAdPWo#!{>Y3GcBZ~sxrQ{ctfGAmSHzrY^nD"
        b"5Ez_zE{MKEjzKAGEqAL4gAFQuJRk^47I5WJ@hnXwoKH`5|zrk<hr^JCiU-C7S4ZL)@Wy=-5?PBBy%$X}0kYl-abFcl~T$L>|9y3(`nX?"
        b"1}H2?6l17wDVHtY^M^#{#Zu$A68ud!D+64h^F!O$L)tDx~gZ_62*Tl4)n5q5C^IwhGm7I>ny=4kK;h;MLZt|ihuol9H^?6;otpBaiBJT"
        b"xzcQQ4~O1vDfz5_D87$AZ{x(NJDN-hd6ZMt#a7!=Vc2oM4mybA-1%<{-;;iS=F|cGefCPS0RR)fZwOdQY!y?9EEf=+7`JYE!Fi94oA$I"
        b"E4R|P98;rl5!d)JY9utPAqzlPKyS-RW=EK=34zMb>9md@6`Q>q+JfiH&Ds{Q?bmkgtq;TepPp|GbJM~lp<4Jhj3uLU?#9@P5(QenDsQ|"
        b"Bw?W0r)mRbL^*5`_DEx8>P4V^UDK4OgJlZm9EX9*;t_HdU+x8lbt-JXDl6?XPZ(p8sK?5x3ca`MqekbsEL1iEVh-EJzES69;_mDh>E3u"
        b"1EORlV00(Gw(x+0p~0M?~KA^Cg6+kt9`q+9as)wM+!j+Uts-jAW{u6NxWq2tMo&iXNryd!Zc;y#(b71#MNNtI^#l9nigHk&av>Nml*cd"
        b"I(bir}e6$IY`{J2;{hzoMX@;6Q6Q@mgCh1Xk|V?P`!&-K8}>XN6@zx2(d44DJ05$xF^pIkDl8C-xj&18M_{&sgh5{R|ESjFZ2uiBjLWI"
        b"(CMikhkc%c){1&kX+=TsbqFe<Bt1G04YD@7yt!s|*1LeE<Im41)X`dC@pf;Qeb~`+@pfnddANwy*{PE`!8mAcwB*}W^G0D5qWO001uBS"
        b"glPkhL?@RNUb6v)t@|ph;ecF&w|Ihgix0niYM8qxT$nBqVeXww+i5tHOXiDm&jpFW{P3%i5F{EZx-W~aA>HDcNh%anprsg+^hw!KI^hr"
        b"!fRqU<2$avNECja(-E^pgQk{9$p=O4so&v#XuO~z5R(QTGAzksVYRCjcM;M%b4YqsnwJwF&~w(T>Nn(h1+z#LYyWxrZN%|_pX+>b1rc!"
        b"TJRfoBVwz~<)4q}n3fxXonrIKNe+#YC)OVkjeak`4hsKa?Ci5*#4RrL$&;wo=VUn)$;NMh`E{oFKr{`w*;2EbcK7C!dL%3Dn7lCt78hF"
        b"@oz)oM~lVSc*B#K0DMVc#-&m>M{$V9vx}Lzvwu}PY<<CqhC+7Itlq(&$QC<ULI)3uA$RydF^a=cXA**$_@QAz-}*ygnP5SW4ISrvJh8k"
        b"JHeGbGwx1%=weRlj4Lzlwd39GmzyR{deQIR$^R?wT(;Xbf*`ujS7fatMKc&Y7d+mZ07&ZpKPKqz>h2i`1R*(g9Ay`gvKdRjpdVGYe&Xy"
        b"zv{YQzu9Ci1<`q3^Hicz4c-Ve?M_6{vgk@?{UJ1+G+d$5Nchi@woU^1q{m})fBm1DQIXk1GMM_8w>OJg4AzBDrR9EWcxu2!0>>H!qV5T"
        b"FZ)GGPVlpB>osbNYV(fNqR=Y};sDjOjJ)KQ*?^fR(Dm}(AgzdC21rz|b4ksvjp1?15Sf;-64NRQ;`{mf9gsf?xG*rm8|TAM-#gVEJwq9"
        b"^I@s_y6-a{bQ~8DQVoM%OTr>PNp$e!Q?=W4-`6280NU9L3X%XPgnN>6y^Ct#4!N`ZI>~AGf2ga1Doz@Zf%m>nQd%+mKm(#ql7gde9&Lb"
        b"=nbIxYPoJ8tw+?2|JOQhZ>@MzN+$>;M$iB<?~II&s0p&k@WVfl+SeJ-0mo!Z>D^vTl%)6e7^jM^7(dL`7A%z$r8SGx!&*~uosDhXSdMH"
        b"Y(%n9@H{Lv54sd8nSoYTL6_>z7jzLLPAa)aLMbDVtBBYz6lLivR<0xVh7d3CCh#-ow;V|1Q)%6pgI=Vh8YuFrrK9YLw!IeQJ)|>Y9yxk"
        b"|SJk<hR3H*o`L*gG;-jdR`G!plDHN*8WhZ_<`+P%eQ|8M!r2wnv6^rA<1E|rR&@$+#haQp}6<*VtK%;WefQ1g&ST#@K+tC)$vqzfnfC!"
        b"@H>C@^p6@y-C3A;L0uKT6-N`kS0#jwO6)@}BmM+RR1gX`=V3e6mEZBY0UNgy@*Or4c$7TN=*m_@ZT%jv^KLUK{-FC(LUnq4N|p}dkACz"
        b"qUKn2_>Sj8rnqEzuYIz2z0kdKV9DtbKtacmcj`x$3qriA;e1WbQZFEJB7wqPa|@;$}R{WdgGwK}#bqPx?kAF*Z13ni7SzgapT1!;klmm"
        b"Mro!kon?Ls>Gt~dz`vk=I!ETt6MjhUm9p#a4!Qx+(cJqM-2soX8t=7NUSobT&g;X%SJOlbXd=mPGl3lu<6m}p&uQ7T0cm`&zANs??<01"
        b"X<CgwCu1*fj6Qigcm4S26GEx|(I+~&{m~~k{f_}-igTW{w$&$*$f~aQSftmpHypmBTuwHnuBPOWI}%p9w32^gc^C4|x;`5c46gJZS61}"
        b"(VohcDa}D&bD3R&*3P_?6R4dpJ8)S&mqBNFd2%$S@0xge=XOzOP*n84%paMc74LFXGANv3b;qq-2q$8=$nGh03!`CwD(WA!P{ToOKey*"
        b"aqGN~pB(g)H)aTF-twP6YUy;KNGI#QivKB|GhWbNNE_7}7mf9f&*MKzUlUNhQcBMWs~Xs+XfQR3)N?Q&`_&(8s03DBuLr_eCY+5hRrji"
        b"l+b7LTFKMtS}uJXX3;<+4z+==EvE|7|+u=9INxZlRq#dU+mw%opW(;>O7YYyC%dt14YEFh1(nI%KHEyU9SspIRpa*^5V#fwE-IaT^AGn"
        b"KKBPA{H`gh)hlr2{F5nZyc8UqPG_dFl8=#J&I<`iG>+8ywLu7n#P8Mzr=MQ^5Zf?w;W?-RV2d&Xnk_(Q-5^H{rMHQcO#plgzp=9UYW<7"
        b"fFh=y(B(?Xzig|3J8uB#-70AVf*%rjqcC_<zfsU4QKk)&?K43-1P9wvkT*3Dt_*0%-B5LCILMDqgi5D)*&ic}>pv<j*9BJogxXkO$r0}"
        b"(Cmej`ob$5dX;ki)U{X#Ea}{Vwp)qIEe&@;Qmi1R^LDdett#ZYM6+%`flI;euPeJS>(YVqi?x{2DrG$sPOH2NEM)4+p22b^pl3g%plsO"
        b"|HK$<#KQpQq4+V^}2{#PvvtB57V`|!8Yzpi3>Z{_IJO5a(IhNyZ_DZ{j=p#q%n5;g7cCZp^(TM177iSm&=lIPzU@DcL2qZ^F;xsgNf@U"
        b"ix}^1+GP#i+QIUB~MAI+ob~4wCy;lf&Hu>^tkD`GtAPhd!sRDmg#S^U%3|SCb-j*mk;YZ#~_?tk$*Vi+*ib6Qd>@)@a%aMWq-KqwJd6B"
        b"o6Hz(;AB~%(Rw*EPbLVVROqG(b}CK8lsZB?gI3)LhvuW5A&+8D*frSZ&atq1E3e^xH%fefyiHocB~QMCEoc{4CMSEVx0JA<|!Usp%WEe"
        b"M`b~O_s}L69jaU`8G2elg?Vr`uHq$$xRI~0p?0ymX}izS<sG)crnf@}>)t4yiBT^Yyy_YN_hyl`&i8n_*CKT@7_kb3^azpC()M=T_Oe*"
        b"V8coZdk<KPP%XQ|`Vya_m5l)^j)-%&>`;=e`kSQYBk=sfxH@<Tq`d;2?TA@%U1l(YuO=jc{e<nyFf_JE6)_0P4(;amvB^eE2bOmrfCS#"
        b"gC^czzmMVM-W;|!3HCpcbI&@@ScBb_Kvc0gsaYj4x$a=v7Fl{9@k<BOrgE#FXWrr*L{?%64I-(Z(`!OG{9c%KO~(9$*$e1+!XK!n>{JX"
        b"WSrn+(-hufJS5Jcwz<Cj27pDybA2v{<-kqA9NFSD>2f6taV-P6#Z#$!98#Uv_=Z9WCCf5DUfsP^*$tdR08E_QR*%Jwtzw=p1U*4^11;I"
        b">owdsrza;o(@10g^wfy^!<=00~BJ5d(e)lIJYIGic7QDTcu&S@D()|BFBjuzUeLLKIUWIQtoccXz;t8yua4qC+@GQ!|s}XQ}#Y>+nQYZ"
        b"9%8~4oCy+2!Vuv*5A#y%l!rTj0P?-&Mu@!sU3I@~e&CeY)PIduIA_NlL|EU&S7$?n>p@=LQ_MlK)N!=Wg#}_?XkleKS#f!#7%jVoy3pl"
        b"Ek%s7enfnSWyDul0#OP3z2l;$eIGyx%^cXKB8siNTjp<F!@bQg*e<<HFiAJTb%ER6y8VO_;d(cW23jvyzw-Won5Gt2TG=w|B706X#NZg"
        b"w@bOWm`3;V>Hq753Y>_X)`MOnYfo?M;R9#Ti^@{Ick<y^^B`o3N#8G&rJlJK<^&)?E24S)O%uMfEw"
    )
).decode("ascii")

CONTACTS = decompress(
    b85decode(
        b"c-riJTbARvj_rSrLNjpqZBL-9tQRF$^|$9gi%aYckbvxXWjG>F_w99Roea?uNl_#S0vj8<=G442>n8P6H}$J_XvePWhF`m8Eye3*NMjn"
        b"ORhRm4n3_Hf<B*1FOso9o^lQCt_I$owjpLZ|%_&V&YQ`?Lsmo<jl7F4LRj$U$rL}x5j~|*19?u1rv7e;!Va^TSav5%8DX*oA`8waj>mg"
        b"rBb-6s*6H+D(lp3a7Hsd)h8}r|n{BLfPPfaM9q@<lYyDKHVFJI^P$gN2k?v*m>{4u}#rpfh8-Q4H4`nkVK|A*`F&)CX<jMF%e*YTh6-*"
        b"n-dvzj!eIbG8~Q_Bucd2ps_ny2fWtD5r=%xRwH`I;-dj@NXZ{>fGTll~o7w^jZ|>Gf8>t4*n?$(0Y~N`}439|LvGwY;Aie28+L@4*Z!B"
        b"{GAW{Cq8uZp)CKFr<Hte-D3;f2T`-8RR46kJGii%ufACZJwolH*}-)qMN&G-}j>pM*k0IDTieEw+;!1fUiAI9LO)X^|6*Pd}V^mnzBK("
        b"HRc9Y#z$&OQyo(ITKW4-We8=s@+y_(*Y;SU(y1XeT`#MXgWUFAw_<76_bWElTzbAE?rh}!`fi2$^NaQ?ndfqUez@<4yo__}U9P=b$qO|"
        b"@FIRbpbDO#3*ZS0~DMoUQd7M_c<M}?6pYc6WE2csIIgdJe`z!y*&uvR<N~>v*IVS(glxn26oVoeMMSkSJS9Y@u(<GhEmr@x-)~2a4WR+"
        b"!4p4j+2<1E*?1M+XJ6whsb^SLcwE(^sKdaJLGm*2cVJgl2M%$FgH$6kgDUtzec<c+6MZsG`VHOdNHO?@-*Uy)l41*%S?X>8nhBwS4@Wu"
        b">yS4ri89@^KrLebQ)?Cu^Pwxma$@uPlATH<j6eGQN(8@s*4N2U{j#Bg0%@eIrueZ4R<jI6vekzP0WW@<{G_u0(#)Jw>FC3~&B)v%G@4%"
        b"g=ln4?MMFW9@iBJM!z_k3`#aS&Fu~^`h<CnP~f`7t!|bAakCLS)YDwcFm4s<F_y=-hb~_wb+&(Z8^CUhd;RGJW=?|s~rDN)PGpi=ixg4"
        b"yrloN-RgvsHccjD3d`b@cbp;Z8m=Q$Cl9f&dE(Z$Yq*e5CbwYc5}})iBX^~3R3<=H$+FFZKd-VXD)(;f-jN%^O2!471OA#i45R#=CtAb"
        b"5RL^YON*&uQT&4Raf7-m=$P~r8&Cd+7vheA9{5m#e&E{Wug}<^ykbdp3apX?fLY0reb&~(e|M?Zt_I=wpjkN9aTk8tJRo4{dxXoLvC`e"
        b"eVGp<{-xJQd^+g)U`_J8;J0}p=<f6E?|cb|FuuQAVZm6W|q(Dc`1X_+O#-}e$TOM^?4npq;WRdQyj&{2A3$<Y6s*TH}1Hyd<c$IQXb;}"
        b"m_FevR~wy~;<0{CECJ`~_38$MY+_%3qUz+q7)tU2}<UGTW2RO21jObKBq}%R0Wc^4pBkYv(_CF3D41R>3KETy09^zooRy@Rr|c=A@A8{"
        b"1v6~qkZ+dPwKfR@0Pl2>YR6*_1x$z)CD8MtNIic5k5fPCvyWQY<PL8%eR*vNFRrl&4wlq!?2Q#g6mSg?$pYIy8nv;C2!l*YI9E;r%2>}"
        b"N;g*QlKe8;PLJV)T#%nIgQR~Am$$yCG^V=eEJr_E08O5&oMw4tWqqSgf9fA{-N@2j$(n2A%~n{Y^-c42BfY}P{<YgTd$vP;VuDs6r960"
        b"=h9ml9zL9!K+j_y%LM-w{^QysbGX!aw7Fly!m6b0N7y^?kKVRjwg<V4ShWr$Mm0co#g)T|62h~vAcND#^T|ukMW7n?g;A1VQ&LgX!P7*"
        b"mr%fDEL`3rSAkFdYY)YkN+vgTbsPm}jRUQ1_=4`z=nB)twZDZh7qWvutSPTEn{2iAXHL1mUnrK+fprjD*eTDjTPhS}BX?2<*_HU1@5sV"
        b"j3VzfPEAJ?2<%B2k(>t9DFrbj{-(rb-qS(s2<^|KzK-u~(7q$xFy@|8&wlxe`salL=d;l{AviQIIBW6;Se#L_kflljp&sc+H<Ne|_1lh"
        b"E8Wk7EL08r7X`fDEl(6W+`tm?{J6wC1qtMO1s+w7tpw>mE?Y7^4BXl3rMw%Eb0p-y>t{GBbSLLldrrGx}bK>16VL*Mao|j6$G($@Hhs^"
        b"Mg=0Tj&2I;CeH;32)S#fsN=>6^+f)r(8zy7w#rmM%bYBjKRwr79!zLeSz7h7`s^=lDN*CfQnyFVB8_`Yt)`Ub<-x(rS8|D#R4M9wzeNp"
        b"7WyQ;wm!q6~3sH`+=JWS)I`k~d7wbR&g)eWi0DBN-vV48N(V-7JiYMql(git}dVy}b5$s>RKS-5POMJ^R?nMPjI#M=cc571t-TP8HsVd"
        b"i3SqF8{zdPQX^3JJ+qrBm&ZiyJ9760mbjNTO^qB>bV{>$j(`&FIH+xH;H``km>7x_VQ<9U>5{)6ZoRvfj|%WYc~-gUFUq1E5QQy4and;"
        b"pRUfD=d0Ed?bqZ<@cmOMB_^3tie)U+QmaN4aNzQA5gW>A$L$<TWI(8+mQ0>Oe)j$g|QhwRlo(lWKTolb@&=K(of-T}~D{DdcC))@6sSy"
        b"N^3N^dISNo=^83mYSs5wXDXv9_4gdb~Kqc`I<9GR2n&F$}>luX|gkpoQ|^ZjdCUtsYqK#Kk#IQS<12SMq&|FsO@B?1yz&f8B>c#sT+53"
        b"e6mDB*B~yuY>?(L$4ntu*^fL%h}ig*^@9DUk1YA2MGr-J8qF#rYa|?I<bm@C&oB8_SX=(n&M(rh?T?;cq{ZF;onL<K4=O{-WRxOWQ2i-"
        b"67k+q>9bTJce_&!AzIkGyh5xA&=@ZlD*ZxRdYR%KEIHyo%a?<HgQoh?j<I``5ntK10r9Zz8FK<mM`S}AA>626E)v0o*R%e`T(2gkHYz5"
        b"~eIWa;dk=cVM{(t!NhhwuT-UZ!F<!21N{FUF;4||u7D2;4}`7cT-s9pJrJ&+2wI+gI<9@s*w9kkj%A6P%l$Xsjzx#}G>3>-tDRNVaf&P"
        b"wLZ6geoNw_nHndh8Agc$7iuv6iYu{`6uh7tfSg0GxQ_-k25!lPJv0q8dVT$j@!`jq_m#)^z>!`D2fwWLQbQ77anKivp-xLoF5M-Mf@U0"
        b"l~E$rt>7r1DYq44rrc4I-q&-=z!*lQwB6o9cNG;{yW(2?`LY9p><|*Mkei>y!OtUMxOVf>o@I1YKu0O8{@aRWc5#!@1m_W@L5<H)Hq%Z"
        b"JPXPf$XamGL*<T1N=B>|j6JkuxymD-S9vF|&<1J4JKi4o@dw6U-b@DLU=uD2rWQ6Ll?c#kSw^Esepy^Q;{sp0l!}<;mD&cN@n*5tU3kZ"
        b"zo^X60d2O|bn(0QIUwM7dk02|>NkVbzwv@$FyUH55GrLS<I5Fjl&#3spdk$avz@K_cn~ZYc9BDDh9nOc(2LFth+W7;fhPSMERF&=<h-U"
        b"J(#w^K;_XkE~d3oHehiCk#wun(JEq0BQd>)C{zxMZhYmsp1;}&lOwE)6&;5$%)a|g)PiktYfZMaiI9uFd6hP(lc5k+J!F&L(_3}!PeQ*"
        b"+trV8UE1na;GZ8oOdcxZtXqoZD(qfEuCS%F6Uw)Df=H|4M(2f2F@B3e3N!zvn76FZ1OZy@l<y{io~w?CbvZ^RNH!;w$ui!hGcH<aKyTt"
        b"r9}4*jy<ykM3@rNXgJp|6W0Q;;(8|Yao)%7bw*q>^y54xE#m^ccx8Uw7I~_ss?(gOhys5Rw`b(N*WYXIYgAY^c$96@`Lbv>lIuU#c64!"
        b"dANta`oD&}KXrfix<|DX^14qIi%!|Eie)D_X(1mu!|wL5u!GU3aNet#DxaO?Tq3oJiO(y-gL;!FvAx2JYdCp`?2zhoo_G19NKa@<qc&O"
        b"=VbMsVkN*2L)0@a#r_J98R?&5LQ)$Z*UekCfC30OY%c2vB(f0=2#5~BW@Ab?vlt+_QB(2FU^o~F@meyqPsX_S0J;E7!a*xIB<}ns4vFi"
        b"UipP*;vWiyV00S?g}kvvirC2XDbH*tK8cGuEfcZ0)@g91tGJc>m9Oo|7R;s13$H-rj_nB!tnWP~17M+kLVJVq$5`H}69X=AyuooZuV_g"
        b"ZRNQMbC&rlcDEs;%F*sFbXTTIl64Bl}jq`A|_uaIh5b9R-OVK+b11aiDX#D-)kSb3=K!DW1=^DXOzWe)_e3*)?0Uw9-V{0kYMaCMDPOv"
        b"*B-gGpnAFCqW+kRz03A{im2j`7b&;atT)747bkY2LkQycsR=+Q8gQZ1<4@EXRZ3p$P)R?oM8Oya)$!fSdu3Mt&;Tcj2Cqm@ak{)5pk#Z"
        b")Fu@q>6uU{yw!ebwo%`r&UN@5-NA0MYxdolaB^?e@+VzH-3P7PAblK<;5$#V_m~g3PJp;^qiLKUv7f6)T?B<Xp%k*$>-DT?nKYvh$9sK"
        b"5L<UXcw-wzRwj*PcT8UKg?yG$NRqrWxh$MmC!b+-R^j3C06-9E_MeoBxxv@Wq!t2_UTJl$ZCe-cLlwOQ78VCI%KLo&nWcU#P7U75yfW@"
        b"*Dpdeb--oqIEOk$~8=yhw*CwuR`*8BPj-qO1UjCFyEryoV`K|6CwU%^>&Jy+bNTh+u^NLgLaV<|JU?3k>?PIf~nk@KGnm%9VHDX%der#"
        b"K!QjjAh+cgK|{jKiy~J-;n+`=)?pHGJz57wfg0GV)NT&|)1iL3=MSPlV6vUjj3+(m8;4q@l*#!ntX=suMiPuMQD4;yOTd)ft|rw198Wn"
        b"T@&NzT$qZvaQOq0!A5d#Prs-vMWtoQ)?<a@-6V5-_{j=Z?sV@85pxtjxw62YFTd`<-S@F%)?U!J2t={f=7Fq!1<&<a{@)LsXd*C!k(8M"
        b"u-byy6=Gkf+Ju7@E!!8|n&}Jn<K%u0kh{C5MStm>CZ|8w(4V5<<!{E_QB(r#Ja@a!m=9N8Qlx*El4APDON#kwlHxjxr1)q0mxiSKHlEt"
        b"TfHs^sKnZ-Bvixz?!CyfE0Eu|j=ekZy%XQ!9;eoGdV`@2$b-7pkL619}0yopx^A9_H0_QFOyij~tx;f0EK%}JnU6Fqc5DM~tGn?Df!X~"
        b"QfgejdzB5Zim%;xv&dP)KG3Cb7X)(%7H!DZb@%%UiNxe5Vg!Zk7Lh~!1~`T_1em8GuAx*E9(Q)xk5e$}2{N=0|ZaZmcBaU3=({+uu4zJ"
        b"6)8k3(#1faVx*;}#!AJBHsljNiNr#=$zD3bwVN`X(QyW4KpoLts)4QXze%Kv$EK+Lq)r;V`5?)(CRc?+w?%gB|f@DPkm;29L_%Uh{P5("
        b"2mOE<W3_u1lNq-KH|fHf?+@mopoGpG8XQQZ!3j%`S2lGro$C~<79#vq(+CHzfe@7e}^9$hvR?vIGmQUK`c<Cp4{NYD^|rhK!tKo+?j1k"
        b"Av9~fUaK9)Ob(FyW@j0^_W87}lm_WX?R{5kl$N$z+Q;`2f>u72u%=XIRlk(+B+Kilr?UR)=TBDRkO1y30!#I}-~k3L$zNon_Hf8&F`ZZ"
        b"t+}t%HdvxaGP6arpl{ZFYC3RJC!tn3bbwT_WEz#(&7<N$CiEd=G*QCK)ene7UP%3NU!ml%35P0{u$bQ}3ay^@k4}iQes184Dosudx21G"
        b"u}4_xG;pK4H#pfU&A*Bm~tpLjdhs)L@(h7+Ob(?uZNJ^q%C%I_8EnfU9fzQ`<6V5_Ul&5OP(25z9dxgU(Yd(CZ7KRjdBfDUvOSR@-C(6"
        b"fU12rQ_{uU-p?;se|UG%BN|RyOmeBUY};Cs8F?d_pl!FI66CXkj(Q;H6A6VI_=RV<oii!e+^?0k$wxU(lNrd+1Q#qQ}S&lqifKktl}IL"
        b"(}v8L77Q&Jfiq-1tM~4G%(S48PU)*R90VOeS?0>iun3sf2|Odo5PZI+WVbF$c~eVcU`P7%qQNoRX}sK{0|}YcHn+rwTArIPK~>6ZDXa!"
        b"7*M%Sqit0W<ZRUtwBh+iuiT_T>kRNI5IiZRZ<(8<#M0=86Cr`$HNM45H2q<%fiET20L7b)#X6f!TH+{(25t$Rc9C{%ezc+Ysh8gYw?=e"
        b"ci;gg!uZ1|H(-VKs2KR2^8fL>T4*5pcp<7xvaUBNdO3RHCzrdLYuc+|~m;|Fls&eQi&RP>EGW+0ty}58ic7{+O7^#Qnny6P;k*N8(^_F"
        b"ey=FhiQ$`Ia)Wwmk({pDG<l%f{fPpmX0or)V(J$(qh7%QD4qxC>CiR|cUT#%TS5pXUVQ(<PKh?ZZ07(v$uLiwb*9rri&jL2O7+dB__1R"
        b"0lgPk$im5!7C!vaGD2r-<7bNUy0^3IOP(w$poECI8#&xub_nk|spn^tg}sM3Gp1Id@219GX34;a@%7&(-xD-Ok?ST#ZP134Z{izceKUb"
        b"UvaDJO8a&65%phHZ<jqT$$X1uV1dmrre!}M(zg^E)P)4p@B?0sTn$M^=?4>)@}Tl`SR+)rqX(aprIiqzXEDMslZ$nU<`m>x{p`qV?n6m"
        b"DUAevQ!kDy{Bx_D%E%-2M7)lAhF1g7y;{RA(s=MLU?Dm)q9fydaDqmTKTwNA2e3F3jl~GRi`(i>y>frML-xraJnbBUrsf(rB%2k3B&m6"
        b"+I@0)PqE)Ar(M%?hg0QSe*pL%uH~3n0iUUjFUQh6oJw0dUnI-iGup<SwBbto)Xm6wqI+-H)p2ipK+;<va;uUB&mipkyf>svZLLwKcH}J"
        b"YZE?kGIpw(dF{I{G+G=S}<UQrUH$j1;5ey5h|ZoGK3Y`zkxkD;Ag`L%ZugZY}q)RvKfwqL*rldsXt=H>of^3un~kIh7(YpNXO2iC=GR2"
        b")NyrFI*nAfR~1nE!^Q+#8nKt73|XlxoUd6o9#zb1~t6Q3XEBJlur%9Z`UxV**cpTPnwV==8QaTth5m=Hijf`t!>1=0!0ec~pMN0?=Uo7"
        b"(}MQ6nFeww9glb*oc1a#Q`m^B#ICRkso|<2^GZ#yN4N4Mdz<Dj#@pAP#A~vGH##J&3sd=MW%vEHIHz|k+J%z^0gr&6DI}tnT{YhUfY#M"
        b"x7I64Lt(vn`3cdk4mu~=i~r9_58gFTfv_OaGE6IqJvGmik}$~5cYegV_#h3JXP!k^ie-4rH=Eq2HE-kQ#k`FUWz_~X?K1iewGF&Pmxc4"
        b"Qt=BMU`>uj1C2T8ne%c(GYh1p5ug!7_rC@~wEmX8W>s`~-6g%`32%Z?&%xN`fGg||CiHST*GWYJ+vC&XT8rf>&*TtJxhwrrbM3cR@nj|"
        b"+Rt_4k+=4(yLmt&Kr=US8E>J6Ue$@!S4Xtk?;WjQ%YlY2<b0JQ5DM&9MdFG4z+c_sdGawkE*N^jyuQIjvU8z)k;HYj)T<T<iKwCzoBJv"
        b"wnEHW_gU<Lx1s9G^l7&8$2MLnv$LEv!rmX(8-Ze#&_K6J3hQ?wB7TSiD?#O)5l;jF<Ob%6s`<Wjp2iSY{^KK`y<+uFAPwXuc3wL|h+Z1"
        b"TS8%kRXk!M>Mo98qa{mWl;BTv*f&JWYtAu(8)RgsFHFHPzi!EAtwOo-1!kPizs3y;$@VgVm4*9LQqhVq(w?*kg~ukb6b+Mpu~~1fF0t7"
        b"PN=dIpk&nj%yBGNbWGFd5UEk185SiH$9!XF6aO4FNsA0ldW9X99u#(BU77Ew_DGMb{YTUzL6()TBPDn%T7>3S-%=<`5GIa0L~V68-F(+"
        b"r!ns!nTTj*j4Xms1J*;IQ^r=iWUdIOfv7S4F;+{IH?#hB-PF-narw7U+K87xe4*^S?XGsp%QFKT^n-?uT!4@JMx*kRhX=HD-HpPfAE*z"
        b"E7xkdd(zt&tL&7sn{*&=$8IeYWl>A%nmcFpFbA-W2KNy>*u>#f{yE{<+pc_`j8*uIPi6j4!E>Zh0Qvp0Z#<PIvFLP4gdBGb_iFVj=x<|"
        b"~^DjJdg$V;MRE*UjaFf$E@?ThIKUb$ycuwhEYB*P*e{4+%PTRIe}?R9UO`8ZCkB?Y(p*JCX7ZnVdz$2c(UeRHhKa`E*O-gg4>|@6x*yt"
        b"Az2uK5J?$5Jk2E<rJ_freS~D9CAm*uvHvwxy_L;i|N+$_;+zexSun@$<$`YReSm~-9XSPzyAe?)z&ZLUXQP8n7R;9YY1SuPK-k)=2xx-"
        b"SB}@(-Z{tMet;v4AQJBglWP;aM7TL23;dgHlXPRq-vBUT>8lZUE#XC;E+<bQW8Le<cv@W$u`qC(p!(#gR~R8hRrh2(7HwD;Qbk-D-{C("
        b"-&{0Quq<~~x7X)m_67=(6Y=8B5GbxIn;~_fvsL~5^>7*>7X{a(L*R@@%Z&w*5sk18<K@Zbgqfr@JDvlNbg`Jk}58S0|G)<*jET%V-o2&"
        b"lBA8MRN`GJb$P06medwtd3pY@3_+U_g)s@Y4%WY8k+m)rd^ngLUrKO9_8zDxy(Rh=*v!6hJx3e(jZkIRS@C~zEo<=^sOjSq1MiHWAs#q"
        b"IrBV|UecJs#P7m$^JQb!RZQ`B{wRbMKWA(WygBsR-BNCV|zBW~v!iBVWM6-&e%;Q+UV^yT|tDxU#;!rX=d)Z7cUP+IZF0O+p@Cy<+K>!"
        b"Pq~v(CAs6etu`4QOgWO*?aaEM9y~T6`MMfmZ;i9q%Vk57##O{!13oXoZ{&rm(27ET8A$qINT+ksj|8!mYEtNs(-!@$AYO`_4QzY7?aB="
        b"=TvldtDHj@ng$J&)r%1FM-b5diH^t8fz%Z@+7L*7uu@d9tO{IRTQ)&d(%`uQrO(}}n74CPu6sA-aD}4H%1yCm<y5L!xxxU=dMn|h0B||"
        b"LBLG~L4iH9b3*))b@KEUi8CK}PG9scIn&^iL*V!J;WNL~wEX>=p>CeUAOrj492$au++ic(sKO=&zsW#f&#O_6RN{{%$&^v3Jcn)b}8<Y"
        b"oXA;LW$l-7EBRiM`cgcI-;5Rmx1+R)TgKNs;g>g4_YZCuZLCdp;>I^%}OA#M~UGQAu|z*p!!gTz)7vR&+_JI@+ksDAQv5DN>|9dQqy>}"
        b"Tq)j@)MwV9%}?zZ{qP>+rqZ+6XuA_{Zh9(<=nz@*6(M=NQQG*#0Le$k#hV!v$1yekJQ?=w;-Y9j9vO5aYc$YX=;PNd<`(lu7&*7M;kU^"
        b"Aksupn~vAIM+D7Qy0EdS6EfSBH>QK_-dQVhHGX6Y-N>}2H5XG%Vm~&?1v!46$vIwK^<yka|7ZdIumw<?*RjC#<2#&??}57VCn>+C;U~9"
        b"3jA0YFxbXNemeEiz}G@Q4x4*uq^~RSvNYMN4H-lhPcqT7BVRGfdwBR8M)}?5fl=O@;W+~G@JEgAQsvu5cMq0LpE9&71Xc{~(##(=wC7H"
        b"2H4?zR;4s@sL}PQ*HltS)V<oUk+#zbWZK~H+{j_4&nd(V)LhNozj(XKBKZ9C<3N6KqA=(<p)97O!M1M^Rd=PM&MuzhaqBo3zg<<@1cXU"
        b"jlZbJS1oVNH-n#rB*8I~|V+gm@%Vm6=EzArJKE;O!dTneFl>S`zFaL&KE&@uE$SvkGwX^JLds=7X?9SW;5(W<)Yz!N=H!c|CRBz6+O4?"
        b"T>6_HYS8=iFh3*2@mfcQ)%~hhWu4hfHVm9l8eW2JQ1Z0D_lq-kUND15F%-{%#aXqiQRUqrgr$zejlUuDp3mQ|xYUDNCl&Yy~m!1(SYXG"
        b"h!9nt3IxHQ0+`^Rm@KMljbg&15h&9%M)+hSL$}iA!oDBHykXP%*RmIyMuDb&w<f7MIIuW<rUoH>gm{`eI`feI=*@$dvw}boUB+Wg-|>R"
        b"_3p&f%c)_f!JV5*GYii`K;Fpe<Iw@+Spljl>yI$iq8J{C5m`4HR$zx7aVPpi4=wt3?9o7JVRzsQY+gxy^OJG(?8reguib@T$Ix!xe0)_"
        b"YKFCSzab&Sqw}Q%y$F|#_Rf=<q%5EYut<YD??s3%EJOwKW&kv<7epBPH@y(<mqMdd}Bg`w2t$d{?zED$W1$%Qufp`$TMSQ&&MRHHnvaC"
        b"kYRT<pp^~CDNs*(}O?Vfb^4H11P*LVy1@AN}Ro{2}LYH=-RxLkNvqLim(_}ZP7vf`7Ox_0O0^qbF}-^lQ_-tYcMz6ojfKPTaY^yc{)C#"
        b"2Rtk#a)X{r;R2(#ju6Iw1{zW7Y{&|7X%ppy{8<JAtPDbm9r=#E)g3Kx6;esVCO^lQD@+LBBZ|DQhBipNfZ-MVvJ_<2i~|UYGNsXl=rck"
        b"m_|GAo@MpIC>m2><(&iP;BPP=W(>URU}t5yj*pY7s*|UBH6VpV?NsNv%_|;<dYpX#<AlzkIA^MI^Blq^5`Hd^e<gJb$N7HJPwRIrLru#"
        b"iQC~}M=$0g4XAH~hBCQPQ(VCTFS2-~k$2=3R&>5iosPN5R_D?kh2rx<1y^+4G>#~dC8BUkXQ)TQv%(iE@EB2C9Fev1m4gyP9;ESy9$li"
        b"*OT6Rl+gNLI)5qeIeuDOuYcmR>&#6)J;P!VP+`XlM9gLI1thUO&IB=hw8ud7I>c}saBP81_mZSWs^LXOW2Foa{OiK3)`y#nd&>jt)!3)"
        b"$)u1%5K%(N=&Yi<L>MSh-VCdRIr6ET&~F-;XdG}?!nH6bkZ57eT$&j74vjP|N35}JXoO&4WRX{QUGqS6@hxQUdyt_-<lpMKFlofIW5Ph"
        b"EQl3n%l~gZZ7jc=y?4*N3wqHWh)Yd)cLIEy83eR`7iDajT>iKS^8n6I5~!XycCCB~99o)5d)pMck4S?zmN1^|O?4ze&e-+?J%#f1Zx*x"
        b"Hat3f-;Ri?SF_QO&P#EAsRby`2UCe?0s&t(GiznxmRYiXOWj3w+0IP3G%Y15{n&o&HAZXPo&1p_oO{(Y)9ZX1|io`h>1U!31xlU>pMgJ"
        b"MS=^bF$+DMI+9n6pRRu^wX=`4F29JK=x99Wpdx5V8^7|#C39=@JVsJ^^dMwosxI@kL#>**MXdbTsd2m*757sQ93!|<jz*7OXX=6>?e*Z"
        b"8x5B>f17xs|zS_#u+Q4q@dG(e15&NZHiP9FRl35O5BKJn#Hx{TO_fXy?G<5C`s)HCw1v-_3*&Bex_R9j0d?1h8dUi{2SqI0hWlR?tpjQ"
        b"_6ZuzX3FMX~wRFzuDu?(<GEjo4uUDARuK0Rmdx0iS4%|&*lFmEn&N$R}eRX4W*aE8*kb2=683oBIbVwv5+{oj0>=I{`hng|R%0+5THhi"
        b"?f5w*(QO&vMjSV#1SmN63{&I}%c-BwILhfzSgjYeKs~Gl27?9ygK;#+-cIK93nVh{#^JGRmZ*`d}T4qdMpm-vftu;dNwK774ZF@5=IsE"
        b"64LFPC#RNgh)RAfkVdq(c#gN;Hbm;0k_}rXh`{cuix?bI-hXRhL?(IP()P;9RawKD(Mb+N6GmqhoN-n@YrFPf7+73bZpgsY-7$~H@TI!"
        b"9ZE9MLO5XNyW6V9z*qVLKK3C-u6*PBj9f>Mtu6!LTp++5^S*BCYQzCUy&+xYSl20|9jn%;2Q^(692%AiK;cJFw=QA~XgsRngFs+;YKQ>"
        b"`M)nvl0!Tx#nMlBtf1iZk;k&|-UzjbE6C5+={%&u}zr6eyjWLtP@xef+ei_E}$>SPbVyRnz8*omfL0Jc3JAvCj57tE@Slzqi;bUd=DVA"
        b"gpLKG+od<0tpBe5e46pf1iQtP@9HaTBJznd=e-{JzhUL=m*A*_XfR{rX2UY(7t;9a@&E<eGmbhLqr*4#W!A=UI1ioMV);cHahK`o*3eK"
        b"usENAnu#WN~tjg$6P|u-z#NUaC=P%^&vnKydzWhtq~toy2b7N6@b-vM6aRxXvqXJ>I@EvC<vEK5()5)G2VusLl;juw12<ec!D$_LGYl^"
        b"iCe(H}^6542-d!uLgmwo>JMb5pv&1GaK{Z-2#V)r(AAAwe}znC$UAW!_oqXLo7b@1{OmNt=0iQt<?tVRGAJWWd&y5dC7o~bWA{ZpwJAN"
        b"I3@I`lLq2TD`tt`O^BUae=j9AA`Cy$%2(R(G&~rCLe1k5#)Ym2pta&+ZK^G`vl36j(^=`{NrC*GJX%_bLqBU7##?vlLgl3yy}nQ5c`RR"
        b"$k4yT)SRl7H0x6^{peIm4o=TLTRO+I@<cHnQ%)kqH$Lid`5a)rFxiQ$)wVUHtXL)zEFKpNS?7uKe`)d>Kz-PJgB^}8w#FOW13bcIlP(O"
        b"x<2uJ)K7*B*4w~+B=spI|6Z1V8HW6~9E9C7C)bbz0gdN^V@PwQgG3JC<GeWW^LSKSb^#Rp5#SlpG^OGS*W73iS@Acl_Qh5ZzX?D!C6?-"
        b"b8L{K<u|kVL~dKD*)+1sd3BG?PBMR|KgD{SsSN-TxDXq(c6H@-RaKRmO`mJm}GEDEAl(a#eb&(W1R@uG>t1BTjR?SJvO1?ZlT!*Xb(q%"
        b"j;2-UvH4-Z2ziu&K}C&8nUJXsV8q6<MWa{<fha|lg1nS2tkQAUSRZbO$G~+Ldfp+;zGF%wnORNBk@>;>xfaFr;Ii_52YHVUKXI2_cWIy"
        b"HDs1vPsD0~wFZ86A~SkWN)G{4)@$_}4UP&5QKNLe3fActV4dojLi#g{dSGsQ++)6!5KlH~liNavN<*)pJrua@hf9p2oxWZE0xn!%*X4F"
        b"+q~OlEDJ$0^OWI&zfbCNKjP1Ot%oj>Jqswacl;WhOfn7x!G!B4|H1Xj|$zn%|h1d-~YB3&7Kv;vRMzh5Nw{mMrw1o23X!qci;s&@qE|2"
        b"|PBAmWbz4Y}QjAWOd7Dm32EUe1d*mZUQwkTVpiGg%yM3K@X`h|(L;&Zm~S;p`e-Vvm;USy?H_vEY2Nt|+v6Vk|0%}{Z&jFbp03UH~&I#"
        b"s5+V^<lH=auSHz<*7VWvW~7N;&Kf1Ej~U@Jc-`7pjZ7Ut~o6J7y#$(>6k@PR0{cQC0GtT@Z$(K&38bsj3S*)M_DaJLYgUsN+ctft!2G1"
        b"Z{8?HDNY5+CCz30#nxr7XBcu(`j!9aK@^LL|TwI<w0nP?-BP-9<o;BSwd`x7hriAwUN{*-{nZ1@|7NfPkW2WD9*6~w5mLDQrBQC#?X0g"
        b"CqBx<--G0bo-15QNYuVHOfh6_)Bv=wFYS%Ra~{0#g;l4lEwckva!k!OBc@&+{!em_|3Ng*>7<Ug-$e7AXyf}LnkUz?v)Bb?>}bdCF^1="
        b"K(sNtH@O%=tb2`=J(4Rx<oL{tk5&o;^I}p@;V7Y&livPSVIgBhfh&O1irY`b{H(DwqZL43X2@qJj!grZwG6GC<$jNZtYPbUJ<<b%Xy$Y"
        b"(ZeH?vV`OG7WTJ{e!lyI!1UD>AjWi%x@?t3qXi3TMpz~1LH;mCCW+q?WGxhIEb<Tp8QP3~bbl1G3fUy5o7g0(3kl#lMs1tnT2=inI_g~"
        b"BjA8XJ23jIG|L&@dHO<7B|(o0|M%%9Ulp0#>1%z1Kw$o=?eQloIsg%R@@p+penO(a_LKstQ^t0c1*?rA8zpDm7z1Mpd@6RE5_K0Nk48C"
        b"GVh}`6fU-=5xUaMyFfRlP{I?=>CSeSwkMb!SH-OsLMaa(SQ*}%~fjS<Je5#`KWW(SqCvz2g{iLwhR0F8Fzl1Z%4OM3*dYZ(CPDWqqLtf"
        b"Vwz>!g9>CGl-%PQG41TE%xx#R$P+zc=fiyhfHnoNO^8Wv7rhpDyvx(=qoyZ^N|Tn38WaRYiRYVKhM4DdiO@g*?U}HBnGA-bLYgmDMo)p"
        b"9XRxK!eIEQ*NXY)em`+CpMk<8Ljw*(nYSv)_J;M4S&$1@gp)MsjY{MqnmDG4`*v>mIs!38Ym=E4I_mYr(45#KX)liAFAcymOENS$?5#w"
        b"ON4|$bT$_F{TmyGSgmt5bw1iRyJIiQgTma@AWG-it0dtpnz{Mx*{s46DIB&t08mPj7el?8vnmD}V8Rr)z2l~J~oRfbu0wf@&A2cEx@9e"
        b"A>2atEF)ixvl-_L@86jyl~x{&>^>yG-X>DN#DS(MH2Vc<AL!kq`yB5^R(}yQakaIr;D6+~|d1V|MNh)VBQ?K;U=XaEqLfhLG`=PeaIfo"
        b"2MTBZBul(8T}fiWUfX?!^Ggdcr*r&lbf+T`rDiZAC#N3;F5APH5rGVs?b4b35^9>q9J05M|}^C`Z{@BZo>)i55#+n?SkPJ5p4r?F$*h?"
        b"9J!#ZtRhy-A!9)7h{+_ED8`Q_kg>)4o*tp#9=lBpDf>NfF7n<c@NaOz_zeLitvN9{p?K<}qn9ct-srq^1WHC2ubQW>=!P_W>s=}l+~Iq"
        b"2%6c+o9V|GLD(upTDD1U4^g$I<+Ray1aj&^Efqn?LQx`-~qT4YpV!1Mls9ee314(d6M3KpEaS59t$6#G>Br#)2x3YO8TZNw?+$_i}scC"
        b"z3w&V&o7Nt=FY^Cg6qq8-VQ%W_BWg#d=1zVNe?2Wh!aiqjAYTso5jf{3<?g@l*iHfb2Z*?!UWP&haB4Ats)i*CZss~62<`GS9oHKYsLI"
        b"J#=X>5s=g!51K34eBIqpvAnkKCj3y+Zc3DQS2Oxyn7AmIdtUxM$<WU;+{sgfU{Ul(hvz!Qim4WAk}j{QESP5A#0d^TlSp)z54rXP(H-d"
        b"Z+J)!x9jfc?XX9l*HsOp4`Ub86^l&p4?baYSCU|ddP|OZ>nYny%2?te-z4nrM;#lUl0Zb?*(O#;l1tTGr*y$qq@lClnn$DY-j_tK-{2t"
        b"qAqtB*QPqQ-g0e$)5alfKkL|vUZ(t#zvbA1PV))(+3&WagLbx)yvGp8i4HmGa@+EEH#0R5|8A9WS<Z@ej5t+ZstL&S+ffsh1Y`P=^01`"
        b"K#@tZXEof{}t))hcnTxNg97m`Yr~76JCz)VFpg@<j4=Lu9rx_3@c$cb^Rqd*rG}EpZQ9A!N1x02YI}2|41($qejPEN?JSsaZH^E^M1E;"
        b"pM67QqSa6|JUT!l_+W^^RYL2x-b4O^X%1O_FzCY333Bf0+QVdZ`WsjK@K>IIJ2h^s_<cUjM51h6Cey;V}=aUr*XH7IahAe^<jLp)0p#^"
        b"(S6k!9j3_^n)I{?$96M9Js~Ju04k8v48P8(RM|>>Lgr=etFJm7pjlw~5?%JT#j1*|UR9w8Vj95tZ#0czsz0<3nOnGf{w`^j&&VRDO&>w"
        b"ZkH?F!<KGn1g^7oIaNN=sR3bVAmmCn<oIK$-W1(qFnXZ-M!%?$!5mxpOshE6B{t?A>--^b4j{9RL;D<KHgssMj`DdJ%8B0GRyzKtj--e"
        b"7M^kt6o|rrQuWi^)0gANV`1;X=tD6m?7jL)jFq21DHdi}6&C@D_ugVVE%IL77Ma>XBOG|WrlIlr4v>@!n&4pNm7t#yTwhWnyKqo9nX{9"
        b"?0XTqzfaJ+;iH}#y|7S+w5LPf-)D}5(At}slQ$T7|Ah}qc6;jz5A&U?1#woci?Sibru0#Ve3vuh72f$)<_u&WvP3hNWvwl7KI(~gt!gZ"
        b"<ZKH++FJixFGspwr0^5nxz>iFS4le)9K^Onci(_^mmWp4CM-lElc0bRghZAA)SndE`D9Zd5uO1%Z4-ez-tm9$uXdq_;Yq$0+RKT1Ws*{"
        b"(~%ckLKHN6nWIshl_4jh;UXl@ZD|2P5)OD3E9Lfyjl!q;LiCq2nE&Pvq~396e<2(W4_PIGen4JA@;=!A*wEii9#A{LsHeU=s*&a)mp!W"
        b")}x$aB+GzQ_(bw`xH-Z?$M6ZP$>}8Xt}+peQpnyBIFB1=Tgg8h|cACoxJZR#Z19Z?r2E7`kfU7R=R&HBL-{&Oea)xW2hA%E%Ricx`QKQ"
        b"cU0^@L&Pq$GWQue%8B7VV@Kuag%L7j@WAVwD%cd^W3=NaGsWo0X8mS4^_mk0_Ia@|(5kXM*!l9$<@fNsv$FYpCEv$pd(`95J!)(!DS_@"
        b"VW5kQ`?;2mH_3e$?2s;QO3{ie~t`dD&sLrM`t4FSefK$1%KyKB~aNWWA;{#>!^+gHXn)wVOq7eP4E@o)O(P0}PsBmZ*w7iaiC=c7yJ+C"
        b"zG_ai^Vgl&_L4%1aXC4&N3aX5w#)aUD>o`$7iqLip;BaVlXACvrK`Mw^T;M*TG!pm9BW4JtmYl+`N&(HC!HwHiL82Cky(b6o%a|q!~k&"
        b"1y?P-nvu<F_j;C!8saP5hzr;d1a_50>={Kw9+<Y<M*TUrz^Gx1@gyq&|ROdnPE<IMrcj`RZ%KJ9xLUk6H>;3I+WDmw`le6dfVoN%e@yI"
        b"VT}e5Em_GyMX(;7)izEHxGPc-yIh9nby81Jj&CjTr7YIX%{YUhET!Z*tPElObKM7?YhqdOGzkA^{8tA6+Y3<2)2Em+NpS(BDM@k9~6r>"
        b"<1V?QI=Ps~u^IspP$RNd^kv(~eR_o;-=PznjXK3o{u?qoOyzI7K_<;6(5D#7Ag<a;{}Qt+Xb1@dofz)SRVHukLl4n9{a}kjqQF=U^``L"
        b"j6?2hB<eOak<D@`l{ee=my>@}P+Z{4_Wf(Z+C|@xz5qh^@a+x#y(Tftm18*T;#Eg6B6q)SGeFc`(d@HPzCIyLFPQ)DZbc3tOr~5#z*3E"
        b"8P6n{%x*bOz)OGsQ86BYU-hCXFsBlqAmhuRg%W&@YYFV9V<S?azH!R~KMU(0K{)oZ{8>wO7kb#KcX?|u=Nv3rjKPe`GIJ<!}ZVT8M@4&"
        b"v(N80|GGLbGE2U{1{I5MubaJ%?0GSM1|HQ>K($7fA}P$hl$JGvy9B2Kf|DatCNPSYwG(u#B4WJG>LSov};=gdcV+u&T=)=l|SD^win?0"
        b"wj76nJ)d;Ln}l7+$N7}LjsHp45a*bCLQb$tmf=9I#Q_Nhm9g>D8G2d&&6B9@R9PsjGBvRcig7Lmo?GZBJv$K9iJTej!I7!;aEnc>qk}!"
        b"C5FSdJ%1!X9{2N(7%neW>|Wjvm-k_KF+0z1h0mke^#{V|QJve_)!oK*z+F-C^r&)UY3px+$7ayHc??&&dHf(U4k_b@ra0AD(oIQcun0h"
        b"1gr~YUZwDX7iW(lrscw+$;CI4QH#<85zZIn_cl~UT>N7%AKkLc=Z9o3**!)k3gOz?hI}8@H`paRkGH~AawmTN{^hbkYJD<nEla|+T+1G"
        b"+((cI4l$)d?+kSsS3;Fo_RTozS6FI-mTpo+DRM7p8_`yY(gMT6fPT8k$BXNA^oc7~JdTOSu=enruSFy{~xv)RAsK|&B~H3-D}1)T8?=2"
        b"RM6Y5a>}U(xudL3$P};`1{xaX3AZxd*#Hol#W|=Z*%epM&{ERNKY7RHLYvsr};aC$g=LMU2ZRmki~(z;!luw04pm{Ab{lz?aLFFiLdO*"
        b"z{ac@K02<2<U}yh8NTVa94!giEO)tQ#@+i{{IBm-fte0mj2I$YfI7+^<Xd%0Jb2MD{!oL9vF%2?6J)xQn8ne22cup%A5_-AhBjqPiywZ"
        b"R_JU){>CgZ^SIbSQN((U)eWc+DMQVcP{K~M#fv*?iHoh*vvc0Se>*JWbt+o_72hKIls=&6$3F+I;@SrGGazedRE=mHAbQ$}$mwbN46rn"
        b"orq(=7w}J&)WHrSUsFaAf#+iF>R)vmXjk?_+Fy7Ca-hOxLm)wCG&Py%`Bq@R~S#|~fZN}gjc+#<?nveT(hZ=z!=J?Hz4i~hh9uP0#CB#"
        b"+(87FYADw}WNUllPlb6IGPryy@=mvV>FnMdo}s^HfksX$-|ll4tgc{P@_9j1i+&baj=8=_})y5~l8F10y%+k_`X1<KWU6F2*V1*lKn7&"
        b"J_dL5mFeG!5+wD&g(m&h7`oJG-9`@N}V^7z-6(qBeFkG<4G<b+m23CAoADmZ}<GMWr<{d6aTkAwN6QGczX8Yn>h2))ccIV3|87s$wb~e"
        b"I=i#Qyz249PQqhv3o7&XA#Mk`SU&xs6RMf#vZ`i{lTJHhD)SO1;q%J+J@<PG>wxe@JJUW!2mZ16*)&5E6I(R9X(s#n6^g%de+=#!G$<W"
        b"ASCSd#xBxD1`#yl`i?|CdgsXBaQJ1%*~so|8Ao+(Lw%Df4=<Y6m8hetg?9jNnJLSiTIH+ZxwAQke%{0lN!fYPOYonR+35$;UrI0tz%be"
        b"!g|1*IPZ@e}(5Lbn?liiIHY+{Pz#5QCTBK$J*-ues28`8I6rI9F{hEsVS-<PMHX5<wmXtt(vQHu6az=^9TLyVB)m)JzCh1iQ)c8wyL?6"
        b"aqQaWf7A?_Yzba3BCXa$Szh&15^4l`8>f);TaffQv^(+s7RSt`}C?jiL(&5VY3e7r+EON9oV;0Ec67HPm!ISNsRmGtmrqj1oE?C&L|dJ"
        b"=Yu&GAK5=Rc`#iUpU-ujVQ<3$FZPR$M~PsIDI^As(FBLg*kZ<tx}6;3ms|_o*xF))xdL%3Q+JN+Hn8d^g$wY1poq2E|ARHk#i8QqWl$!"
        b"0e7>kaTIm;T*G7i$P5#nzKWWQ)9(gK_$zDtXa$7-FDSk-30?;?^b%jP@|qh2@VZg8i4S}gW+A<Argj%1l7E8uiW2Dp<eiEM3f&-jb&3S"
        b"%L4IA^iDHtkoQGv)}UnQHOIa{YIf4^BVSOl3Nc@hTCwzR4yza&j;HD-2=w1~iNXm9ZX7@uPj7WWePa>|wUd5Z>Iu!B=)Qu!<Q!0#bGgr"
        b"ZRLh<4xz6QDrbso|o;`(0t|jiv_Ex4G8}-_UR<aDEt_~JwfriDoBpIT*$mH;_`OpB3XDv2!<t>f$Xu+~DrNE7zVv1c&ybD;&oOr^VhLx"
        b"G{L#mq=?WwvluD*^gdMm0H*}War1c)bka~~n~MFqqPWYPyK$hE+$fo&Y2HsY5o;!kS}@GhifvUtfCjPSj}=s(#H8VW$49%bOk@)|igmc"
        b"~VvVg=?{zzQ;FIEc+@SBbavBX~$a!82(VOZO@I&Y%0b_AN4Av_nb9Q%Ge?suFd$`l-j<c8Te$eE+HTD|d*#^OWKkpgm2$K6;qGxv-fqH"
        b"I1tR^;kLRLP{Ykbqu?twv=1gt8N%084+=Ua}-FF5P<MzJYy3KWT;n1O1AwxPkCsUtEnww1oz!hSZWS!vym@!w5ibgpvIWqLH87?9Ch!t"
        b"ZtFHhW}tLa5mjgt4Jg7iW2r(w@>fj(GTQ64%>{j*!+oRzxC9sRZsOuzn4qqDPq}0AFf1|<(mKS|bFC3_v}`@kvf7juF-uO(Zkc;*N+lv"
        b"boUqfh&`2r-ELBo<YB@>6L6y93Q-E4}RIO6)zk;d!Cr)PIH>$9Ds2}z4ZTv@$W)&x0u1kqeYTb$zh2nH7S=%d;GIdkqP9ObbDSE($<_&"
        b"Vt1~sO88tk`f7n!<+<peFB6~}`ySN%`XdeAR{(sS}^<hN1H5_%E6kf_Z}el>8g4X~5T_)2Ur@%d>H9Sp-5l`&SoE(C)%mx4sJymAiAt#"
        b"@$-TFxZDMwuX;=ahkCq5xumOyEX?Xf(1azLz`<ReD95)1Ympaufn0Osd@0DlHn_21UZ`af~40Ll}~Y`g%!rJr(yitKHEr8*Ioa0)cvat"
        b"fUL>(gJRv#H1!i{L$?ue0Bo}VOJzkvSXZN8Thq1Ghpp=u`g<__E!1ynpwb>u^BSd?gMg<XSVr)7Ww{;uC@?H)m+w<SZe5cPa)+3iAw4<"
        b"6Yehcn!iHGUcD;I_WYul*WA(3g<hvmBnSMhBy8>bE&k^uee((5kOa<ObLMUriUl0auP1om?<A^=$sRtI;32p9fRFoDT==(|Slj{iW=8*"
        b"5G`K3Nx55V;{3CEu;NF5|qz9z>Mm+V%P02@cztru3l^+#tD~sxO$yjT0WUOVX)Ryb2{L1wc(}<$yhkN<}Sd@!#0k&w5eQk+PF`pd_-i{"
        b"m*mTb3PdwD*KiQaOwW@TS$;9osckxEaF6^X7Px1Oj2q^7miesZkl2)~V-kYr59Uoz47mCpC?N_@YxsRnV^CJg4TO^ppeIyO!K-=<8K2F"
        b"d?qsOj4fhY60Wd_!}Jgecq60X5gS4$O-V%&r44vsxg+sK0b%t*nhx$IXo!&>y-bNf<>DXS^B>2+=t>hD{l;qkwk>e<ZYq$(X?!569wqQ"
        b"VwGR2x_v-AyrxfMZNj}45g}|`ik!Ft@~B~QQ9z7mq%J0a8#p@iS8`WNoe@?#MflalkFF3sK(q?w(mBrYA)~wG=-YjR(hhwxIWSpDrLG#"
        b"h_3gfg&ipjof(}OcprpyV_^F(k{ZHka3fw{42O0+k)^pZm7*EsX{G55A>}s!2+t>#o=amm0DL8lDY`LqzqT(fx3|kN*x=maU7rolOI6D"
        b"a84FnvV_-rK!b18<H&k%F@uB0}`3b!;H6}c=c`?e<x1+&p{C9rrcz^gJheFb0DehUn*jOaZ&d%cPQmIxA2J^mE4DzpSp-7{70QT=(Y6j"
        b"%F^Hw4pIbl#wo;^$Rbs=KAT~*9wg<|$0b~#@$SwL2>a$9tc7;Q);(d@paYE+#LI2|yH7m^T9A%(jJmRhtK%0`sA_phb>K=|?&7)nyi#g"
        b"+GUDke+NX`C)#makf{a=%RI!!{DHJdF;j(xr@@P47UMawGlWc73wsQT()A`i?Q8%_2ipYEh_X;s2&+Y7v&hDmI=c2a%%znbQstm7`QiB"
        b"q<l?8KmV+(=;1D4(Ti-3p$+^j;0UITNdw{`{DV4VOG0>*Eq4X%t6>v$1W*<Tk9PxLsu=i-T)`_@eIvrU0ABs!Y;Ba|8`csmBPHH<!k14"
        b"oQGBUMEV0=u^|Ble<&#$OlYBab8;klvby5IH=I#<44!JteIa^Ddb*vd$)e(O@tBoK)iC}>Pi}NCvG*}<6%}kPw5D)_MFa=*N7p;(i-9k"
        b"U*K^elw@MSV1~j{KK;Lc_7rz5uGm^E2bZ8C*EsLDuB4$yy5>OVNBQZdUj5VSnc@idDG6@QYJ;q$-pq?a9&*_es6lbtLq|lBb!UAHkQ^|"
        b"PI3=@^G^fGlNH!bKE(azZffX&E01=5&>`M5LFngXlKdx~{p^l|37_MLGmI1_QVFcAkp#ngKM7nl~khlAN3kdwqSGomF<ZN<8)Gq_F4Vu"
        b"urtcyhgJA+)Wlg5PTslR^jy<94&R3>s+xNHSkk0VQ})6M#Vqb|5^e+6tu3{c<!U>q`JNOd14kwNJe_^-lq$AT`o}jnie#$zpk1kaV26T"
        b"%efWxh?42P*Ys4&pe@Ul#|iM&#y=#Ihm4g;VPC97aF^qY-=85rASuEusIotv;);bK`sZ)YQ3oH#Q1M89!H~bG#FQ7F%89|X3Gg#CiMtO"
        b"B2HX&qOS@Jg?BriLFx0^@_*p833@J&+sYnhiIjTWsm9kk)S`qBs|lb?@@cF*L{nBFAv1q2eUP;GmGnXK{MXY5Ni82uA0+pFJ$=v?L}tH"
        b"}K4`mrX<j2Bl;4i8vQRPNRqnC$Ta#x(3AW*sJX2YK@Z_Be;2mt=+ZV&nIzyHm++;q$j6<!?r`wR!s*&#u)og1(rE%tzWY<MAgB^V<(Z8"
        b"EdYK~^A#V02`y2WfmU^D-|(=WH0!R8O?ms@1R+3-+y8HeYpm8)Kf7@n-IuBtK|{Zd80yj3JzQDbp;2mGEvHK=NCx0cxT!y0WNf%{C{z-"
        b"ydb{ZKpum+F?)U^6W2XSDK88`EO8*uszYmcsc|Y?Ol8xKZp6lO=w!m~58S&=H=@Mk?l8(Vp&nN|(uu7>GPkSNV+~^7=QfXthSnda-b0x"
        b"1uG_NayV?eL1wet0C<Ib^$vGbcNoo^lzex*$V|MCy%{xwi#GwP&>tUHwOyl*=st3)3BVrrRiT3o;Rt5L{s4?CyZ$~ZE^w~Gyu8ngC!66"
        b"A-jdyD58C$SR%HEW>;Z3@!+0+J!+)M9rME@{s`Q!mL)H`RV(AqT*sQPkfR?x7Zc@s;nBr(<>5(b*YV>?v4OO>mP}gdj_5nk95{*uR&!o"
        b"Pnvy`MA{(7QSRUBCROju@G*stxp_1jv3-}l{oZraQ^N~C~B~U;$ov*j^kyavf(!O#H(ym&U+&7myW{thT5KVZ-s~wZpT_BQKN@<C6Fxg"
        b"$i-Xyz+gS|5fSdAnX17}im3FaKGbC+t3C>e}NRfDA&NzN6QtlQ-Lm{TN`)%zX%K%QWCPD>(mOq1x?Tlo5Ka=0n?&Qnt@Kfo^}4M9y)MF"
        b"QMhDEv*aUF^UEPZ7XE-Z_&N&Y97JiNHDKKJ3z41m}%8X_zT>yFKd;Y#7=f0H|w@%m?j#S8G)7OK7r9c=xf(!tnFOCO!@DZXq~(j!p5RO"
        b"O=J-Mt*d6>D=aZK`sw<X`I!jv$QCfYlomBw-|v;aIF!SP)`D4X;|1CVgMF;P@zWmAzSDb?TdK|zN<!kk`gI;hzTO&gqI`jbO)ptdj&Cb"
        b"4PZ~+@*$B;3>f=OP?WssmqAfZ#9WG7M^D^7r&0pgV1@X)aI7<Dj;b?iFqMhV4t@nz<u}gPVO4164pvpiKsbGffiekijb9g1k_+us*cCx"
        b"nR42|~fnB*S%u5iKTd!=AI|!Tn(~zv~Ze#5Fabe<@(<?z5@|z}@99jn+78x&xZOtT(+cqBv(b(>G_vteGz){t=s?du&5C=pOdOECaTk)"
        b"XcN;FDm)P6D`f6VX1cQ!(;D#pa>REXDTRM$*ojmuuv_qfZrc0Qi{^l5>y8Wvlr6CQ-dZYu*@`|Sc0K`%vsA{@pEP$J+|MbO{X;7wC^5s"
        b"PZ-mKBI!oUq{w-TR?)ck4a{^Ab*Cc#UiLxKr7)<Zs9~eAdaYGd81S`s7w2BEi`an5JFL4Fr+Yw?*oc!Z@ciGr)*2pxb4zYY9~&aT?k^a"
        b"&gToPYczIo~b9gkrIE0`^%^@Ej5#d+Nu<^{2Ll!f#yz1{~ti+jMu1u@+^dd73(@w=mVI+Ez1Z!Qv=mZfakY6O{+y;VDYU<cnb+ZKnHRW"
        b"!*&5}lS$S&{*{x~vDo(JuVOY;X-3m+#RM@OEo`7~r-fN**G8mLO*rZ9c6JKO>)}nr_#IwcKG4&U;%#(k$l1%=$nte@q0KD_+&%QLz4lG"
        b"H?;mle>0J!p$*;M083l{+g)}ZS(I{h((%3fPs)K`Nz*P(9&uvw4p3%XAok?9RN`k9SmYeDmJBwJHNWW6@sTf4DotWQHNoZ2b7Hjg52Ja"
        b"w2Ata%+w;C==Q6qo<Ey4}0F%+E<mHAG|+lUM`0YHSKk0;5W7~^i1V;+Ufa?GPo1^QyWIg=ZXK58?zqtEW}sR#%X+a~PF2g^SkBLW^o54"
        b"hL@Joh+WU>Ozgek6d@^<E^v8%pl(U?w12iAZ={Io(LqV7SMD4L(#mJxV_)kh_Di$9eTHAoESJ<jvc9vnp<0-76{~Z+@(_Jy6nuQU+=0*"
        b";f{dm_?~ZZlGmgRQVe|OSiYkP9)5xbO+gvBA?<S!N!O+tpWc16hpMozNKwm(JovTBeoSOlQnLccc?L7$uYIHMrP4Yn6I$t0^csm<PE06"
        b"<Md=_#Rc!N{iYBwseAW?5HN?0?&nX2gh?OvuY`nYa5T}8zZo7jxDu~w#IP|uchUO@9RDMsWZT_Y@f%-B%p<jEpneF8_X*nM9?cC*#EfM"
        b"lsPn4raF-qj{umuqzaXAc+NniaIU9mP8ilT}YjQG%fGUXyj>x;SWm)`F3Fpv-{i_M*My$T;r;^Y4$n*D;(QWrH3Vq0(a)Ru+P`+gpHHM"
        b"(Fgvjrr&D!FX0Zbun-GG%ywy}YBKT(%iPDFZ(cUfCL8H|9WfSoGreE=H9sdQimPrgKvGh@AyYizNE4dZVQfk3c;XQcnWam;VH)_60|s5"
        b"BV4u0c(l!3_ADWMt5(aE%wpN}U}tn4pPHwt`hTCV*i;9HR7K?R6b;{Dl!{Q{;7pmvvGGiLv~q3kzAh)QQ5A7On9LQrYiJxhI-$S`eL1o"
        b"d%W~&QB%=sn*~q1uJFWmaIgm(efCre6nbnRZHaI%$lH<8TVzelC`L7^N8#5{fMy7MT4ou#AyJ|V&Y7xdT4?4cJyLFJ1|R1qqXD%oq5D&"
        b"(;KR_#cK~N?Li_`@1T~7u_%!hRc3x4{RSZ{g)#u(7RSln%F(6b5PQU3FabGv<)PN&?@rT^_oPXNp{I8Tj!x#iMHzf)U)~?zfGWM8Fi)O"
        b"W1oHC|=AqKv(-P*Py8Zv;gn3TYmCYw6(8KE;pO`=o6`uYVCD7X*UW^(@<`_ahrA!&1#WsfJ=F{28vW(6r0$9w6mQrMQ(zG~WeR8aUiXU"
        b"WZP{M3+GO1~J&=Z9%3r+m<f-xI>tG;W45R$SXe>3^;jGjUd_66vy$L(Q}ze0k7yho%DDY?M~j$_nKaU!Vo@HiW(9HL-8c7fVN4l*<8VB"
        b"uzDGy!;q!FM>Slgm@;H<N`8W*F{}PJ<tiLS{(H_>%^$#-%KRnJJiMWeDrxEdM&#L5u_0lydt2z-ieM{C;>Tc66^z3vS7=zRqR}!K;^h2"
        b"A*p9>IET+S6{0R^2vyEBw+Yb6nGbU-VtIdSoLWMFzp0j>WuIm-Urw6H<J@^H=E3z$#}F*jbI1U?9${=bp)X>L@$;6UmAy^*f-13Si<}Y"
        b"`e-h=H-#Uo>6BulG@)g=4;!@^Ew+wnv28rp%0k%FTP;4nJ<BmKm<LPwQa9#8lj7EtmIW^^H-9niX-w^qFZx;{8m*P&(cS7i_E{yMz8T="
        b"Dji9{o-&aUv?%e|K#R4S6<B*<I_r|gHSvlc4YY4UTRG&j*$3kpB_+w;QCn6QsGBed`n5+cv`;K=0Ooj-YT|Rvd_`P<nAxA3CStxV<{gD"
        b"q)UXT+I_XInk)>Wj2WT#?@`wEjQ(;T;QoyYh12+pqnev9j7jGBw2E9@{-435exC#i_a{?stJBD9-e!N>~OK_e*FOC%iKqfoU+gBAtM-6"
        b"QPY58)HpZAIxVP<avC^blvq$4_R`yLq-V!^r7@BVz9O;8|5KNMdttc(MRF*&i+2pF6YY=>`s${QJSk)|@itSnP1m(VZliP?b0;`I5y$A"
        b"pU`)Bc&@GC#}Y+G5RhGgNBiHFuj7xt*uek?hMsVy`QuBdZ@En1dXE$&SJ<@)aHAcvl+jL+&Eecokxwe)feBliiyr!hW~m{+E&HaYQJe{"
        b"jo2H!=>qNS9xDECWyp9--G4trhELlX)O=#ay`ryXRi{%7JmGkH-&`^U1{##~jb_%s6Y{Of(<Q5fyuBV1g+Z~O70c-;A(An1-;@zA(v7D"
        b"S{gg1|D?W^jGQqnxs?SrI6{+XmR0*6`o|6WhI~00TPik3U^^FE~A_d6GWyGqRI0puXqj}-+Mhg^tP^cWBTckZp$mEz{0bY>_abhaDfhy"
        b"O;G^=_0B`|^hOTxV+iFHj93(GZ`Ojc$1Pd}NXxgC1i^fgmlVHuaPbSD#xExx)QsNEN)F}UmSmxSixdvaR&99E+Ui}FjEaA(Cod0HBh($"
        b"MJPusq|e{L*9_lV=sk_&Y~swPr34$|pOr1?=p7B=~Ew->8AM2sfa}5DiO13%2r_>9s{v<w=O(H;gO_bi}~_s8NJzrW|ucZzY__$j*TT+"
        b"6uIgh!xbW;SRyoB*jNf?Wa*7jCzqDPR1n={X6{eT*5L}P;6M)W^ZPG!@tGjXS;}NZ)(!7eBvxFkPb<;fz?57%I#^}?2L5QJGNzpl$cL7"
        b"TdM(GQ_i#wwA>C}inTrJ-52I-2F-vs9<|4mcFaov{1_7Q3J1SDe|U{8{E@k0_#jjG$9TdeG)P=g-DLDT_N4}-+Z!z?1}XO(v6M(`M=Ui"
        b"Uhn_eMhN*l^3(zhZ2O3yPN;U%LYQf!_6Qc`B@?0jqOTTh7J?-FaO6|DvCm&M%mXN35$LrX)qlS#Sd|~P5@`VjSFbsF1VQ|1*9@tY<wVC"
        b";~&`1o^0(mRPM}_dxV>aNeiL1#vG4)~7gsTSpTHK7AXTyJoV`M!#)+1v*F7l|Dj5aLLWSgnNSW;OMSyZ(wCOSr$&N1c082qZP5t<|TF)"
        b"CpcOfAt8$@vxPpHZ_q$L|BVLm+ui3k^JrvI)a;BijQORSopcRUYnjPZ@MFd;|Ka+9yASrYa<CjvgyS2Al3VwQOEB`PMp0e_OuB;pB8s!"
        b"8Zir=5ZMxXh2Yp@K9d?6*TBw+%iuF>=J)aP36!H4%Qt8n#^%YMT`zP>Nyn83stwfjXD{FS#e0==x1>rdI}AZ-twvR44PZeGbs2#@}g_5"
        b"f%!=NFIlf;k|S!gHR+LVBO*L<ZRJ#)(&QKuHBfDWm8M$P>;!|8$H|hXded-Pn0^zHS3YL?R1>5I++VNEbV3Q~bga1#_`bnx!RjpSJ4%~"
        b"A5`LU&ETi#7G9LbPBy)L~w7rE*tZ17(so!MX(6i-}KpJ-lEMmIl9l81Qc%Z<ZPIm~P7R?02okC+cSq7)HJ8Kcr(}Y@{L;Qq}Dnj=@XZ)"
        b"iq^si^Oe|op{1hbfMWh(L}ipIr^it`UQZeQ%<c{2@&Q#zVy04VPSh#|Kd{wPj??NJ%-iAC%u_F}hND(0Q$W*5DZ+ALu}gs9qyTGf9xxx"
        b"dS}HqJyk5-jMQ-~}>A(csNp1tO=yAy>>`gS>^hS4Z%KTB!WArv%t<3-mB19~4)EPd?~Ob|_cyoMl+LEa$=#8NBJXm(CWY*Jnvo<_WPSw"
        b"}U6t$9cVog#D>FL&r(Y3OIq6W5s0DH~iLnh1&KZNBXd;7A5;+l%;FSDBw2{5&6i?v#s3d^$663VC}w(^rl5e6|b91%{$OUQw~JAZVMl*"
        b"G+jP0Dm^-?sV+9&QFuKvf)+h2P<pv&Ck%oC^<tI-8pbC2L)9r?jB$6&D#f*r`t&UO3QXhKd02?F_yI@=^^?1#RiU&>xv3<(8p}P{$6M_"
        b"tDdl-q?Ue`ebY|>P<bFv@f++{9njX+isf$j`ur70!K$y+2rcG_`k+EH0T&D}isdJkKewH?bf~nhdWsG5GW1jH5Wz1Xcp%K%PLYCWuXMg"
        b"TlQjo;PsORy)-Bj-}eR5<*K(|~vD;q7`s@^lB=Va<To0$#?s{Q^23q_)?3K9(Jsv70Qlp`8Up_(hhEU3GlcWNW)J>3!W78b|$%{dqngP"
        b"A;iE|;8A`$88qdR)|hRveHe2c<u?jIOvRLYy^0K0YqBpMs|#=`}Kk2vUx;4#j*co7uS}7X7hIbuGfJk#%0gtkT=MeDjHOzGj_giHMB)c"
        b"a7CJ@0GZ*WH;|eOpZGu$EH{%WHRH)qvk9J=*ze@&U>SKTtufW=pWDfLNeygdPvGh{jF2BL%C7OVmYa(q)YME8hT6Hk{fqLrPO1C>MhVo"
        b"<c4!$%5`5@VPGb2lEpTZYXgGe<WY%A7V|Lp!oSz|uCJpcBP|W9a03D1L5FYtn+c^s!_v9gGxc@eq@l@En6tS<;NiKDxkMA_`KVOlE+x1"
        b"iaC~6n*ewmDcy7HdlW%3gf|^0gB|NsM)k6KWoQlWapj18|KTWB8Ho`S$knGyZG1O>De=&BUAp+no8g`6O#ZlcKbcL80q$`A|H@X;j4nC"
        b"L2fdIzIn-&y2Y+rs44H5AIY33P0l)6AM6lf(R7Tg~(&Swh^4l9EZ`;3c(46is}Dr~&V)HnHCY$xT2-}EHVGnP{Di6{pJ*yO=BaXuR_Ts"
        b"VcxhTWG9+a=5BOAH=1Y?oStgu*LEal>2=v=i}I^-bwL%;y0b=*&F#In$g!S`2TS=fp|k&pODN{@@7XO><Y!%?0zkl)+dRk3!zhFLxke7"
        b"i%m@yC#cTHUskcOtk68k1se(!dLDNGEz;Es4jC}qNy<zB(W;o0lJu`re*-NXSkFdXpx6aI}M3Vr!8SFj2-(9BQpI&`Smt0pIR1gErr)6"
        b"ztR(W&9kpZHE*>O{y@XX%wP|63@ac<5`qUz^xexw;iN8{ej3WoX6$d@6LKN+pwffG+XRyVrM-LE>Vb`>V+5ftz^-ZXZVDB33U(b0)XMN"
        b"p%qBX-HHIrGi9K2}_Ob36SXM={c3pwak0X=*KuQrl&%GFZ#+A{OA-og2c8%0!7c~xa&U?`3m?Z9<QQ};izg!Dp*%~L&8-aY+FCry+-q&"
        b">{E~1q5y`3Ii8E_8n+L&xH2s(*p&BdT5Pvx$HUbk~88!kaVyf9ut+=g);;ZqctbRXPejCf%F3UQ|sr`z>D2_mys3NRXt@0MAPp@~FW1+"
        b"u3*YE<MnDcOw?8$Me+iH2#;5nZukMv3V8#)?>+IcG+<)hwBf{)N*iB`nXJWmSTw1q~b)$uc16Vg_fwnT>7rF%8DULVFgsHn_e;0g}T*W"
        b"4>j<UZXi0its)1kqW0OZrxcY1u~otT|IFPmTVkX;tSs~{l%KZE8l945m=VlAZ(JhA#T3c#1zFIK~BY?Wj8lQx1jlzX3OAY(0fnxHqJ|;"
        b"x53gdmpl-LD+UT%wc9$YqxXYd*e=yt0ohp4B$KGbP)YHF`RUY7!&Ii*ihePhVC__=m|nR_)=qAkZFWC6&GzPi>3pouJn|=cR~!R4j*Tm"
        b")dJVH9!+^UY#QVZ2fT~W_%_CNNnNIjYftPxa5zv!pn#J45JW4Ig_`s%^&a3s7Nudct3?3sqvQ<FHtoeRWxVy9MSE}?9&6G$@IhI$J0nk"
        b"kv!@;W7{^iJ)!yk5^e7W7;Ue2E<n7S56Rd1b<UEpBxsR8k58QsWDz*uG2JsLwV(%*=Cn9HEE@}VFXbA@POW2R#7!j@-6{lXplpA6@Y;F"
        b"F6JWM&b(j2==V&HH7I2-X1m69##54&~0uuPRHVJZqUgGIs3B_qdF@h7Jnqc-s447H@50TM66by!gbn-frm{#<JkT1Iwl2!Zm!}A;T9L<"
        b"55;9Nek**M)36GBlzg8zVZg=JGQO1Q;fw$_URCAb&+e&w}lX;ssdg5@;mcyNtjYMReop0e{ub52vyaQVILiXb<{CABiy#6D{29b;J?Kp"
        b"ifT8?;NsMV?>tqi*7cyh?`rMNA2F+;J8be=YR20dx{30smfM{OTJrNo?@Y?>YS$XL#KGP^A{QIG$P6*IfnubKJQ71|<YEevXCz-eFdPa"
        b"s1x<*YpQ49Avvj_aOUGOzI`?{kESH&A=H0#~FEfW{r*r4vpoz$~(yhu=EXLJAZ$AF)L_>P@_~DhLXYt`%R~lFr7v)f}N|_jY92=XK(mj"
        b"TQt(EcRPkeb{gp?7KTSea&$tDeu$4Dt5oiTY1oOmFq+r1orb|1c{RartgAAmQV#bzKl-|nT2%gMlDDlTsP4&DsR*Zd?@Exa>bH+EWsVY"
        b"@M#a<RQfOY@TX9`&fM>(iy^FQ+9x2K{#4l@lHF4`>IA^IhZ%YCXHe8wgpAp$8)KjdV>2{t)k5NYWUdsx__GO7~)d2uzDS^iX=x&B(lQM"
        b"ybe0H?Q#|dCHn$j#<beuh*#5s$l~;nqz7n0<}q?^{_)jO~A<G!qHNk<sq=6gtB^BmLuG>{|MCmV@c0g;h_Le3e>ve$;*)MVb3P;!|ak2"
        b"$oy;USmE)TVDY<`lPdmoK`jz4#h}ani@}!T0+|9!lQO6m!VDWtkXQgpnQ)+xR9=1lTjw5n&mGSpYzXP_>3xTSr{>>GpCCWR1gYJKU)^~"
        b"STg%CkfB7VC2<uE;?X#GbFv;-5{*D&yLZbxIwna*`V)5W1%Tc0rg%VAoM5JCO+LTY?7#!u?Com;O`pkNr>s*y9w_sU<+K%^&HifbCiIB"
        b"&T26-p|R(O!5HhQWR$0+I+!?IiEl^Fp$l+$1ZwIDRsp;N}5H7TDUvtX#{LhRH&gBm5TGMx`evw$#s%6SxXGpur3SCEfrLP8e`hSV+6Rr"
        b"ICAR**qvxq|pr)*DT`780U|RDFvtUS<FtlOEw$zBqWor0(OrMwi0&m|UF0IK`+2qe9|0S{uu>gw|uYJZ7uYGVd5-Mj-ZXR7a5?=%3QH_"
        b"!(tdte4BZQw%22nBqu>r?@iPN^n+7duK@`CQ6Jzh&jZDh-gEi+}3lX!t<{ohMxY*0u)uoGWl*@ZDh-3BNk;u5)1Z&fix1R=X&nnjgKnQ"
        b"FV<QS0%O1jAe`O3Nv>jR8au&)Lp4y9ZPOW}_`tyidQhrE*_N1wT6sNi+sSwtY(}D3lO@kSftDq`2iXR0THj~F07+e8Iwt7b*p2CkSR0q"
        b"q6x@ZP2&}M4Ks8D}B!vied2;_aiA~HYuizWGp9>pyFR;NmPcc~{QV|J6LLmc%@*PZL4Du|@9o8F)U(~|WkqiE+$m<UGYFykhAaio!Yr4"
        b"y}GZpcr3>ey1<-MTzGOJrbxJU1y#utqF&XYw@{}^aO+C14=Q_BCYcDg%a=;y<bxw$q=-UpQVC~Ye%aonAj*zXs+?us{dyp*R3Q|wS`Qn"
        b">?SCn@>0+gOad4?-)UY54v4r2w?I0?wrN(|>%x+4})zKAcS6>HNPcoJ`(m{qjyc*<A!#0k&ubKK<u?lvs@i!_9jW#cs+W(JWq%<Vv+2Z"
        b"MiynP<_BBv)a=gj9Jc4bcc2NcZD&Fjk7YtN*ZaO-cn9iZUwh+D3)}Wa@s2Ew(Upw$>kY4NU=lb2b%K8<wtOv&#*>F9rssbh=PcA`g7__"
        b"0GQzSb{nI96uU~;*e(<hpplecJDf8_;9uqt3YIR^91(wi0p%S}#1{rBBTE0`_0WWNH|8F8X`LPUH52Vs{h|l?wNk)?vT8|y4OgiXYvVF"
        b"i@or<AxIQ<MMw^iW02x}IzSysc&+hLP2Y67aGy!86PJq{90xKlVH+(-k+t8iwiI$ZjO21x@q%M_c`L=paFjS+h!-U*B#yA*vHv89OtE1"
        b"WN-sIN55ocY+vvr)EEpg})1#WmIMw3etrm$&C83}APu6-o85qiC5o^~cA?qHFs$qX%<2N_=>>0ps6t_0??e3z=|{w>D%9u2cV7Q1)u+D"
        b"Qraz~1i2@ba}N(i*cU_tl{IvDc`J`uSU^u$!|Tr%GZB?!=ZuYgB0kGd0T9mer>F^B2!>R$d5h-02IaJ$L#llyCPys*gn2e~Ro4ioLwRX"
        b"=&L4Pd&|HkWE47y-;UXmaq$U-E)zqnnl2ZbZdS`sPLxZXc<kQW6T2iw4g-kmO@<qlVT-z654nOEEEV+$v>>sDzylNiGdj4HAuEQm$?S}"
        b"jqR<dOOu%s_@kDa3o<vWT@rVxZlDTf4Fvo?4Sbo7j6>d}n%yryPERTzwP0pOSGP(aPtFcIuRHIiakV>Yy$6cyGZQ9=B|y4XNIqeq$Z|+"
        b"Hru&#;q#JyS5oZ%1s3uplp^fpkcsE`l3YEk6^JquyxallXs(MI}e<kTg_y=)3@><9Hv@zJwJtGvZZ7*R|Lv>6uic3@#0<*}rtzliansD"
        b"gC;F;Za*Qh}9{K<=q=b}_OAJjBB&T#pDE?9FCEECRCj`a9~mrXc_lx)yF;om^q^&}L*)lg=GNX*<n#qL*EZ~*W`M%Kv3YHX}#v)S%Sq{"
        b"djz@JJTmagd_K#+0a|*^6$)(c&}hrex+F=60m6eN)bQo*#(8V;3rr3QMN+z2naha-`y`7IW0F$e4;b;6rJr;^U%KhiQb`p+v@@Aq|iB2"
        b"dw0cSqk?aK?{cmXezw+%ph;DvFi}?&FK4DZcA_Yl1jD@Qo#0$6tMjw1?*4~gJ2bD%2x~GvvjYp?BquFnwTZzJQALP6fzh2%tuU~s!_Qq"
        b"=6W2J@KeJpDT4Ou>g+n_cgh>ShQZ5fot5rMlzSvoaM`405K>p4MObbyd2EgE#Z9$75}4pPD#L`k&y}y|#*mQUejMi}#zL*&IA($q3-t&"
        b"tNplq6jN(aJvCtunbi%Msp6Jj=I>{q7%ec!;iXabnD4LTF)g(zwF;oQ$E%$<X)p8&Ep%M<p-EOVk<$y*CpMQ*4wGa}X?sJUJY75?NR2T"
        b"LP2$M1(%!R55VUplNn4?ooK7ukMXck%vEFxV-Tia1sG??z?6i=8DJf{fK>=|-Y!ZUpU5&{FHd#LI7c8^Ox?|W8zqaw;e^Txtl2A3*oGZ"
        b"wQz5#8Zwjo4X6Qz8+HWwq6WqQw}a*{u*6tm#N=CR<u_2U3ntQ;7~nYdR%Ef_r;tP!My~2}4q(i6qMGWUg%2m^XwZw#C#;KOXEDq{pRcI"
        b"e73=-eGojYIQzG;t|S$uwyVEwjW&6V@>l;*HLz$rju<|)!@uvI5P##y*f3DX}e%<Ve4`%F}vMSO{jL%^Ik3TZh4c_geQ)Mdw+|F;L9+w"
        b"%h-M<sp)UEAZ>VD(nYiU5$nM#@pW0WGBpj93umDMY<Qn|$h<e0cl8)CDpSGZ*`~@ZpoeL1l7n{$bOwp0#a$&0lDmtmGwB94MQ&O<EGxF"
        b"hb1+Q}laUCChD`61F}nue#63kHbJ56Bhi9dzY(l3ODf<?5ev!bB6n>)C?9AOBc@YZXhe)$=WrEY|lNZn3ESO{;tv1$ZHHji<laWJ`0?="
        b"m%M;}g0LK2|4y~{th(|C~HDk()1|ArsT$@lzgUxJ(EDl1AQ+flI5BL$*DJ&LD6GnrEwhur1C+mAX+Y=@__xFfKboF7A}EG%nyG(zrQR7"
        b"rw<rY!Jt@sGlct+YgBG)H>EDoD9cP6bJ{Un>~pjy3q>Ji*2Z{E#zv!3%7R!47E;&*FY<X{P0LsdzZ-r8X|OXCHkZl~&q(A0P32j30{Ee"
        b"Ge4WjxP8`jE{bGB2B7Wonsr^7DDP<!e2&YVcsF%&-y0}rwfxK6vial@~TABl9n8(MY*@}$9&0HI881O7#t?3lacFn_M(goeP#JmCEf3v"
        b"Jq@lrNsJ+hAQV9h^VbBx_a}?s@Z(v8nc_5UvO7uv1!xCW#{Z)W>qoxf681zZun&6bEkB%!mRpp`F+ZH-tZOQ34y?KRqpr6FJ4}ghp2m5"
        b"}3bW*dDH%2=)d3fLFfj<IX5S#SM`V3Lk7$&8D_zdBn6n>Jnv6ye;!@}mjgC@>3#FCS?(J7b&%*nJrb1?2xd$1otX(ZB9%L)S2;5nSaW?"
        b"QYt!@@D7s$xJil$rq0`>**Ei|(e|1N93n~*V4T2|tWx<3%zOgoY$2lha?AzGD?T-d^e^&q`3ibx1lkqt93Cu3YWsmb3BqDB(SO<~<EIA"
        b"g`+XHFJ2#8~7XqrZ_Uq9-ex7J;f-Jr|0d;*|tj619X_k}kK|vh%@<Xi$w3^!_7o4Vxlf7^EN$(w#uCgt1AvdD6UG@-=BJ7k!%f!dpEb+"
        b"DAmDH=ZXMe%_k}P|u#SNciaP{aD&3*qepspJyBUrkCQXq6MYXWB}^^=5>}CQo_vC@;<yr+6Q=t*L;!vqZhe+7Y3v==p|L58P|%pDc2P_"
        b"!xDD%aDR?8?&zgRGJ$k2j%;fo%E5f-5I$#1m+)N*hxgNJQ0|x8`d~|~4;oIRm8EzBY|X=x+&w_4J8Lvcr-k(zPxju1t@rhnp;7M|FxLC"
        b"`QU!faq9DsxSfhH?j!N4{wW|g;Po5ToI$z348jxfqCB;Q4F~_pI14bfVV>}L@LGX89#_%&?>T9h%zpZ;VOS50A3%ZWHhk)5A6ZSRPHAd"
        b"`wABr<;^tV1$O6MuYe#~P{w~~-r(}(EHW8}zWZXb&e;kaqo5^PfYvq84<4a=?nv9jp5|GN3#XH(3bQm|n&0Fmk_bfy}t&LvejK=_{D))"
        b"jtkwBgX!G9sm%2^=9^YFTd`<;l)`x>=w<lT!!8;kEK-R$Zcf3xLCk1f!V5&*~Nn$6R|l&E@%F_8C3c6$T7XwF#g2aMAuaHvu}p^J)EgV"
        b"KrVnoftAub^r@(FP176^P8!{bJdOKZqpgF{^kWm`gbWPrhmMkn6D-%uCoY=f2Mym9{;Y5r?xOKs^3MpsvEaqG`3uIz;YXCC4c*?J|}(*"
        b"jmp+*amXGve?WD(-=y6ZZaMJox8B1>dGnJZdf*JeU!I;zuB{e12O965JpU)Qs)yS|+!79(SGR=l+*d^Xp+uUPSDA#eZO@_kUnJSymrL$"
        b"U##vUS+Pi{>qxEw#<>Tu;uI$~j`8+-oN8K`0-o)^*p#+HG5bUF=c?e#_Tc?GqoHicgwJ1krr*4&_vZKD0qw-;ANn75NZ^J9_qK`os-v%"
        b"&(>CwNV4ARw)gR((}1Y9hkAyhS#t2gO%TB6<%`Yx{doh?&JKoFHoC$D5=$8(=z^E;e1(9|7YVSADsF3M4Zt67MSmBj`nw38ps>JXhHfP"
        b"bnnBWa2rYFJCvy8;9RxqA+UQPmm#ZnAt*JUgOH1HE%sT)twX!;$jRJ%pqSE%GX)vAH=r)zB$8My!}RI5$4Ld4Lmd1B|F!z=-r$^4mtcH"
        b"~8jg^)}vHG_pev=j4beg?D*exnQ3gGhC|s=B5Wm@HG6|9oL43x^%5F8OoF*`1E4Hu-q5VA}Vr*V5<r>tC0u>(jr7Hd5dLkaHDa=5q8#&"
        b"iwW6u-hVErWlmj%S67e1u!PQ`jq|fGYsVV*=_Q%Hs(QHikt|vm!^Y4I_$4KCPTLh0fLv(_Ues^KIE>>?!8*MMk9%7BhWWlBnH#ugtFKf"
        b"kMfnTiASkVl-Ht9_xgMIDWqd)SkA6IeasXk3!9b@4V$6GeXv_{aYyMhj-wTY9kp~{lms_{EdjDNZG{h7#){^MxE{B9CcS|90D}x{>I!%"
        b"wKnv$pz=y+<yXwi)+Uh%vlG?uyLg+9{YJ}$R>aDgl`&G#+IMIPsw-<@96vHC!CBi*4<!B$b~a}CNpde&DG0ZJDBu(sTU*kCW3;`EPEun"
        b"?^*9aGjeW;qnm!{U9B_N4nx5o<S(kyR+dX#qG5o)ZNA>Q<{kt4{XbBwh*<?<U6Io?SR7U5PX5jwD(X6Ro)Lg2!>Zn#Yk=g#~%fHF_L@I"
        b"W`~DOb(aRS|{6|J*z!9nVr^mem6OVb&Jzjjl~%8%-N=F*;rmTt^Mek4ZTx`*f$=@q>=sqow_KuIUMRK`Mo1gu3-C8$b{87B8BS*xeoBd"
        b"<~NcZ;K74u#3aa4xyszeBru}es!j=_eI2Z_Pz?-|4#4*G$>ay}kaB>2H2DD@*(|XO!XaNsVS;rKi29;j7H5J5cmkGLDOZ6M(wKc|NFyy"
        b"fg+JNDHLXz3ebT|G_#jW%3l`SsL7&HvJo*uft5e&B=heS)!ta3<cJ|ElGbP(@Z!`>Lc*dC4Qo^qWu8@B)cs>OpL$iw8JMYRCf}ilW{Gy"
        b"==(wMR`l(zsWkL$A_y6D=G$T!O>aq+0Y@#1kNLRK78bqiO8krqpn8t!a#BNFW^WC{`yOIn2jng=+M|3b6OeSr6Tz6gMDy3Buz-~4(JNR"
        b"^a=?57o41=9W~t-@)m(Z*AR*{Q5`Kr!SUeqpLiadMYQMyPthGE_hz@eC!e@SpS2eWOPXl;_2Gcrt1R+Rv4?>$EMbXffpma<I5VvK$sVB"
        b";8OPRAHc2O5&JN6BX|)N!r_K%bvB@C}F7&#51y1kHt3nQ@3Lm0@M<N@&+Ml$x|(UHKT`33hgzD)YH~0pT@5iI?}m#2HGnO=fybQV#S#F"
        b"$&f#7cao3DJR9PiGGZ^=Eum0iYCEoE%Rl4T7%mnmCHmkHFrGanho<4`+C^^OuBpI`9_^U9IK&XZkzSa|T|X1A?W*8ZN7S`_kf?7Sefp8"
        b"4_CaJfaZLP$y_9JoRfD$h0_a}3g_C8L=;SDEY<u!&pfeDzm;`S?enM?V@2b=N2aSV|@`p!&CXn`DXz$alf!xVim<)CAO|Z%v8Ztf-QGZ"
        b"cuR7K~jl&Cm-4&>%{i2{EA<v5ii^@Zl_>Kr}epb@Ms=Gw@Tawr!;%X+#Bhhqs|Z1YkR7BggY0oG5A<}wsBq&&d=+xU7AnQdk`vHRp(wz"
        b"{L)X%hiGdM>5zY3Ew`DttsqYOjpJDZBx*F)|g}LMVLN&Rz5x7%gCQ!LplGk(gNyRRV{wpiJ=EsYP-<g=8BO-+g<wO}%`SPAFfHITD+Y?"
        b"+oJ-@?$&Z-x=D~XUq-W&=8QUh6lKK!VP3WuC}s)nUdR;hE#Bi<Q*gPD(AoRa$pCQm{iqki9iTh8^~>6vg55{enJ=<!lXfbYl(FwVM^8T"
        b"Zj_iOs_5$mMed`Q+h~wa40A2%Vi}yJlw4wiP#Y<$Bmu<4nAu_;V+^g6!~^=Ms*D~fxNTT&3+m#G-sJ|88#p(GA5XKM#Ym1$&BhY*;bS;"
        b"@sCQLLX9cscOQdKwJ-_I#)CP*7V9aR~?xP9u(mUP{&<ZeN9-^WVK*uj|L25kPH(&s-Jwko9Y-N(vmRrf0QzWNE52#)EqQSsoxXy1gl=s"
        b"QvwW4&rAeJ(;wEqc@)m#3m61=)H?u!S$s&0%~%GzO((i!h^__JKjH)S>S#y@FwXrsYU=@^31kkk#!pj|0Vt(i)1)mR!rcX3x&4FtHxc6"
        b"l~atwxNhUIpZ?pI5#8KGow*j|eNihYTEQyJM>&s21#{t-LFbBb`EUL&OqGTzZ>w2ed!|-U5i59~IDTZtZ-RZlp6#zp0(|Z{@D*!@&pF<"
        b"$zPrvk2Sf3R8V7hW1Yj;W(F2|9P5fs6T+tQ}09>&e<x+SpE8LLkyC4zCYGGeR)n{S6>|Q?LeO!+BA2z74QL6TW?zA3tnUkCWC|ve`gL|"
        b"5*CkSjmWJi#fa@f&tuLgXO558`tdp^b;6o-v{RD)0_Rn^7hWb+yztI+kB!qJ9c^LV)7;3jP6621S0(d-j9)!W-Qvl@S?8ykLyH_9x$Uj"
        b"uq}<H!aAqkP0Why?R+*j%Ic_3)ViKDoHt|ZHno#$hA6<!ZM*Jl)_uj!Z)7@bNyr6s&ALDEjJJ)HB#58*+YMNGsuq_XP+t-;lxn}ajU@E"
        b"3+^4?`R!xcDX60!tnL?QSaJLXZffuG2R!dWu@Kt36?B)VnXE6RQzb`{>)dhdnZJGJ9-XVJT-y0=(Km*Vci^3H$^<t{dXvELX6TCZ&VW_"
        b"Z<%A!b(6?Bxu&(79ikhgEV3RDj2ehUdo>UmGo{t9B0Nwadc1_FC}GqtKgW;EfNvv7no**od^~Yktui85)A-O~--P)$=`L)YkJoh4mG`!"
        b"$f(uSh_Iold|aFsKdGdgqsklYsy0KkQK)e=gjPM0iGb7;K2!EHnFtA`aK(qgyUnb&g2y{kf^+I$(;wfnCVC^4AhW5<e;|PamGQN(ALSd"
        b"1%4avwvLP%{S=vPl+RcR9L{I8!w7hLMJGA)9m75NI@{HAlaqF{vOTEdL-W<moTVY4H<!g!y(lpvR9;O?-b)TAmN2|iR+d}?);78;eeJb"
        b"nHLt^oxyH~Y`RX<LtwYik4V*+`xI!YXc|MSyFcoV)n@|TiB9LljL?=BM>etcnK01%}nc)JCU@OTAk8>uJ`-YV<C^9#quXF&j(z&4L{hV"
        b"Gvp!#mXq|`bf3B6(7Ood+^-vUx_PSHcQe|b?bkWbT4I0azs+`nv;og2EIJ8sK(UzNgs|FXT0u{VRi1>_XtKmPWH|LCn6?RWZ~MsMn$$K"
        b"2MwDF%R_va~md&n`Ay#CtpA0z(0uDMBO53t@jMB@Lp^1B1*ADWO*6$*u**=iboiK=ORTIGmO_$pF|ZVKA(PxKBj;I=Kv*(7;16*zfYUG"
        b"VheX4cH^Cl0_5VK~BydZ=Ad}Jb@BPGa1iw@^4H5gB?ujCsN&PjE!O>WOUJ*N=OGLX~SlA8AJH`f`GcMF-oM~aNAawVxC$ZI`y)#@%3_q"
        b"qYWPnO>W0Zj8x~LYb>nR0S+-vo+^{gY|N!Q-cc)xX^9l=Fvq&auLTY=En=){?i;xJ(ZsekVLbH3X_TyqX~Cs2Pm2(*$stgtiq}sw8`){"
        b"DFMr@qQPJq9IO;dJh5V*(>RVxZbJG-VIi&gqv0L!qcLO_dFk2q7N|iM#N8n*n-#k{Mv+Nc4T1~t$gfcbtI`2zZ;ZE);-KT}B&X4R>KZd"
        b"W?kAGBLso!oDWeQ51%iy=$%jmaQsxyk|ZK&R0142TiRpo7L6srqMJrIfNXE7-u0I-%FI$2WMsa+z7DT8o&>Pey}6IrY#K<xV2D7k%Ztn"
        b"j>K3>-B5p9NCM6%X&q8tn}Wb2L0Kckk$|{i&8{%4lo}0@-3_Uu;V+HRsoC{dJ5Fb9-H60m~&r%>pLRkoKeMt@)0T#2%(+=DWt4DJ=J*M"
        b"V`SubLYzc7Cg;1q1wCDs^6II5ufUl8O!hr+Xzp-Eda{51w{F_04d)JOt~aPLAAR(SkD;JhKvd-RHIh(^=K}$S)t2rz9vU7Jj$MNYzm72"
        b"U2zS`M?prKmplchvaG@|w%25FYblkZ3k((em%=>pn$HZkoId3<!z1TU`po1ZP2l}AJ~K49ee5#>(~hjL?oIz0s@VM*|C!L*0!RK)Um7~"
        b"Q|8ZX$nmxSYOT$#K9BOZR){0-vOlhxr+R)(f8$E6N7lW+_0HI}>ysfI1UEzs%N<rcwspJY%(GsXJyQ8zM`uvc%Pc>B!9YM$mr30`;w}x"
        b"yf|8$U$d`yWQg$w6q=c$qzZCFxOI>D$n?j9s!e4Ki5|H60q!-O#KqIoX>d}#r#Lr<EU;V79Sjk=UMq8MeU4@5C?M`4G;6&2!hb9driqz"
        b"lo=l}Q<3X<ZVwY1xArcvJWBY0!Nh5cyyG^|s_7@Ti-LvXMK^{|B=9GRQ{8Q4eYVyFfPkwPl{M#A!0EXo}gCEHERSY)Y^W&BA4AsTp8|C"
        b"ss1RP@JMfHUzbe5n2Fi)d~y`b8zwR0mXlz%Os{bBW<qcB}g^tnQS(c{Pjwco}t}oE@{t{(6J;zqiKL!;K1!(Q=&;fC@M+Z*pav~tz3c_"
        b"Wvf*l94P8}swn?W2{-|B4x$dbk1_UqWcfus`eSf{QQpefZ(X+9W?aN+;Y|>LA@?7bq6=iqN`p-5<ACUwXHMUgsaERNY3YNi_Un^zJ>D}"
        b"}4nL5|E2ec~-hgTkEunH2DCwA7nI`}es;D(JsY_zcGG~cJPBW*_;|h2l^l!je>?;L2e4-()yQDLkh7!v?kk!yBWvJ%?VOAe#vikY$kiB"
        b"Fnz<jvg9%lmR+cCeGa<)!X?%{8v`(We%iEie6)~NqNX3&b|8OS4=3@8ZO2!{wQ`^;vhI88BAcg=6+;q&=D=63lW>fN2ZN=gx`X}2nq>="
        b"gXG2%s!p-che9f~dox{#|967sS5`8QH-~4sr+>Dqmt}>NMe+#1%*l<mzD9rRi&6AXiIMS^UelNP4Y4XjQ7$Ml|IjLiz<B*iogizcbr$n"
        b"56w?-P}d<s`vQLqsw4f^{}RT{3HS_h6rAUE?JNuexJ<rgx_FlMb6QeB_>}`545J-n2D1*v>vy}k$9u<(?n!9nzQ%`)B@1JFDrHd5rrEf"
        b"{nij^bMH2+u9V=qqT`VA8Bgx(DVSXnP==AW>S01|Qv`}<QRNT2nz;1F7?MQ-uH=$(VNb8@!Z%A0YSGJ<m@C(&yb@0{-`wmJ2iOT6#AR0"
        b"GS2^f1s1u_wLbXG)xb7Soc4e7rQ_VA?j4L8gA_of`ABFoWeFkXrsv<Wm*@1uUw?@s(1oQ=(!*E~?WOreFLcm~VE7|O}Yjcu`EJ^l6&CJ"
        b"1j4jQqe+TSy{yzJXLN&{5H794Bnt+d;X&ej{sWpi4TS@MJq_POm^56W=<$RxA#KG~HUBdxMLB`f-?9^^OCc%Nk^6tr=A7y|{3QfbH`(3"
        b"PHi5gS$gJ?6*RmXOt|yH3cE8?sgUym#K#QgBzgz@@s)GOj2%;d(JZZP%t3;bhNqy%ZiTT`bnrSSvj}Au0)HPzvL_2qiRfem6vC8IofvK"
        b"%^Xjmd<&OiZ^#OBMe5(1HMv%1z9gE4N}!!GeFf3UOV)Rq{d$&v9}wu&RqQB6jA^`J^C&Lkjj<Is@suHfPD5wL4dkX)n<QFVgk21M1yj+"
        b"_uGnf-(u}*i@&KscWWdYB{!2|!GZ-2I8Zy_wA3%QhIr%3)pb98FC>Hr3v5bc8wOZ`QG_eCTFMmXWUy<C`jtMPG_N8NdU^GWjyx$XtKjg"
        b"MA%`0uO~hj5%g-7X&aKNS#G;mb-kMA`nCyc!XiDCtV~3_fzyj9~jMGbxEudbSqe7X($<03p-Ew<0+(GBHGSLnUIVcA3%D5&-S%(gUsa$"
        b"z}7tV$bwQm<#$24iiFU<ueE%+oz3&(2o+}>maf}doXqMsyL8ZG=StWoA-C5IG$q0bEc+kNZX@BhQ!{;-s9La#F#0nE6_@Z>38qFu3Q%d"
        b"|vpPqqRatG?*SP%5e3xDaq;&v56YBoHo#Qy092Ltq2dq4>sv>L96f!F4p@O6R)eWBCo-Xf&}sMyAGugvc%N<(59u4j=>WOR+@ogY|ov8"
        b"IrU-xFQjjvnS|tv+ikn)dw`PCg`1)DSHQw@AeU_rJ@Kfp98tLxqm4c#Pn1iAun!KwA0%FnC(fOnK<oQmH?;dOoN^$YnA|~Hz8|!$lGxB"
        b"61rRDOYbJ4EV{{`O1CGK4DNI*0GSGv85J6HwGoqYRX=A9g_iy+e+uC;?*L}DW@&MFnfh(!@eTCM5-+nv(-iiWNQzv{f0Q@kk@^UfW(l0"
        b"Rht?DvF7(3>LununRYlGHIjad6_W81>cELX3?Q4$UMJ!<3v&s|dR(C$tpx;Ez=6Bd#y2=w#Or4&tip1uc--qkIso)QA_cTn_hQAX>U}p"
        b">@{tO{UWtUGooG4z&uU*TuBu)OvfAf*x9*{ej383iyHj)D^A;dP<eBIS(X=Hw1%iAp@((-Jv%;CM?NnGJZq0IT?EThiuQ}{kT4*{vyA_"
        b"7&*>S`s`fyK0t<YczEB6H$Q^;}gxX!Q9GR-#wEUITeT=Lt(NGCSky3dVQ%xXt+9N8`JinBbl;&#)Nc%_vVpyv`{a;&(4<giwIiQzM@W?"
        b"CXh<PZs}5%VD)5*K#Bbr2$FGI*s)!kx%l@)XUro8#<pohIk>*T*T}umX(-zA%SdEywGmb6dEJX)rnv9_)e4>SL&Sb%i2Vw=Q2v8CQ!Q-"
        b"pyaL+4s+d_>6<@oEu1z?mcorGrM!`d5f5p)XS7`KU;f%l4me9gwlXQCDLp${dU%uWx;5Lg?CyxnQc4<HT$zBiQ3s?37;<`&))JK+?n5>"
        b"Nj%<GoQ%njvgs@sD5+Toe05VU>AkUU`Xur2C?0+o0c9@pby}{`%Z{)Vifh4|mFRh1etCrKWfmi@)O?GS@CVCz4&U-jNjGz{?A84z9YN>"
        b"7t<x<s6FI^}oClxN3ENf*X4Q>{B#ye;9&f`5R+!7`eGd3u+v#`YdKla`%!Eqhe7X9C&@C+R8?FrmlR<Ec!-!cDLJYg*W1Sn@T8BOLruY"
        b"NMaw5*mQL0~obtO{`w&tR`1Jwr`SPJ5aH<L8jD5&NS8sFd&93Q)P+h9(0lm#qSza`~iF+H&;WlWG}$5XgA)lw;BfeUZXUBEqrYHz+)*p"
        b"K`!AC=xm@%}zUmi@yqHWb1o@iz3rSB}pFOU?YS>SA?gnmc(l3K9<eBCT1&?X{fD1@}t-KnZ=PQY7MdQ$XDBtS3KCMHZr3XF_v?ze#eEH"
        b"m}j|KkyOL+Nv(sq!}Hsv@y6kl02BOXsr)2@RQoL73ShF<f0bnz1_r2IR*K)!5_lUEZN~AP_Nu7%jox^`YGS7vaodKW`JAIA8U1u?<&|_"
        b"{^asLFXIONIG{?&GZW3}X&#{6i)lo%rq{~r^`<94=Lj`*r>LtxoC3fbq()3G9oUzvUJDsj;8)^q86}XY%NghCsPFJH%JwX4guszsbr(7"
        b"=l^mU%b8cxeiIafw1VXNJYghC8{Y~c_1Y!$NU;2dPl$^lkr(SS7NZm#wC4XR6_uq4uo{D8iG8FSi~y0;uX>IBH+iC|znY=iv+T8iCjA>"
        b"scFGH?Ii(dO-cO>y47&-J|BJjeOE{db(ByZ<=-mi<N(#&TOeeVq3kCF(Lyp|8XRvtq?09P%w@9sY2Si5*J=rS97`MIBET-jKnzLQzF}h"
        b"xf~ymckj6AUP<@A*IlpyOq>rgB$=_oc3e*q^W>+M>}icyXSFJdqh<fD)|M@=2TB3OzXyuTYFBuSc(PPI$g<hFVxl;(Bi3#6K0YyhZHaT"
        b"x*jWg*J|Dm^t+?FcX_IFABXRWR+k#9TBvaLa^h;Jc{D`v2gk6`OXCl}cD<<#tY42e%f|biaS!V8hF|YjxO6QLa@|s6%%`xPK~An3m$=i"
        b"zFBO~$1tASAqyF&tjxlF`bi{LQ@{JXU%wSaFmDNbG@TEBiJ<;bfrZ3aoOaL%4NJX`LyTqq64s_TVJ6<!cX|dATCzE+?ZPr$;U+iLU<R}"
        b"kPu_}|VDoowyy`eM0`(u)xIV-wi6+(r!PsV&z1y7K6u@VFwS|ZoEnV_^HE(}_<#uJ7zEpJNzWi5BXlG4U-$9jh$&&K}JL6kqgyl=|+y="
        b"h?HQp+~>1FF6*Z5V_AY17Y99bvLojpqb!#ulFT)rCw-*-hmpX%&T8910dpWx(#~bUsqLcV|E(e@~V#&MHS47$5wCQHDa02n?3y6`nw?o"
        b"m6&a9unFEX>$2z=HX7Ny9Ri)O&+nwAh#kL9u0XlkW`F<BFkY``Vx9jD18kC4MNKQbiP<}Y>XpLOB4%;+10DK=@Q;ynFF;4<<~j9=r{_y"
        b"QV5PAm6ev@9a@+^p%|%tc9!MxS#05hm&(#o00F~&i2|*q0pv~OxSWW&ZI{nD8wT<bxdg(5i|hafSVT>hfMbq<{4f(yj=$t-@){|1l?Ag"
        b"V|4igaC`xvGO8#V)chW&^@+4c`M&8Z<?wo;1SGa11d7dv177v5!idkrYfIbF74U|YC6T5-sDYguThn9p`mPzv1IT!O<c<7zN9kw=Qssl"
        b"-~QCD;zrg<O7`|oxamhQrn+}HPKY_h@YxVj&b<lOkSb0hagw&Jsj_Xe6}zOY(8$w9rwQ^F(StfL9dR9lqvlU7>Mlg5p`gUq~F1}2h-(1"
        b"5s)6@68<>Z75_)JIE`iD&4^)k4cf=%ct6Q7w$G9dWCVXwaGXJj85(3@UefQ%Qw>M2p7x92NEI9AVV^y*h;O16g8(CC?ltme%K}q18@wj"
        b"cmOR%Px;2oa!UU<W-I!FPo-+=VcmuE_($T`I)(mW;WwQ>{C(b{#??ceKL^(KK+>Y$+i$<c4Gu0gKr)(1n1kAS;!#qhpQ=OGF1JUD>IqX"
        b"WoNvFzsyTS&a9A_lZbjPg^q1ce}khV&gA;db|G?%ox=WK_b>bz!w;SiBb${O$0G}m<p)ROUzofjsJ1HTXf#}7?i!~v(ygj&4@Lffba=2"
        b"P8^+Ma!~oWIs6kzh#t{v;k%>5#51~MOT$&8k0lbI)Jz0=xMH{vFs@N?sATq`;R-a|XK~}VF#cN5)g5FaDnkETpgP?6DH*-1uN#8FgTg5"
        b"yyzCV4Gc(we7Nd+$tv=eK&AM{o^T`aUDvv-=*B7}EUfpw}dRK^4R?pkXo;;bcnX;DHEj)bPqWvan%^nGd!{Tm<&t+fU4ZPfYIZ$~b5ZQ"
        b"EIC*!mfr$ngoURgd2%gVMesgd#VD7p4IArUd>BGo?^Fx5;m@E6L9?;wp-jVD-zzVcR-GQhXol32TA;zpgiY9vx=SR$Eq858QlqMB-`Pt"
        b"VT3?;LWQY^w%RQKR7KHB<r5FQj~u4Ri|}*+C0_vb%SaKGk%|%9MMlzL_c)}O(${r#{Yujaf;QQnFW6XZl!A3awcYd)O3oG2WH&*1hfLF"
        b"KdceMxS?L4s%5mLZ}g2Zw>+wnMf274Zo`O$H45pgl#g&s8?I&?;#wrSjW$!KnrM1GK`*V53|Qd_EuX2UCfkB71`<m%4tiEr+-sfM(ly0"
        b"dlo6&G&B*o~6(8_8e?RLKV~vkQ8DtV_y=rJva=0Pyu;8UcF*M?_L>E-=XG1H~)79pj#O0rrV`1D-FBOXdfUHSEIhkxxW^M~xv}5L|>69"
        b"&6lB-z5ENg>~ApwcuX1b^AmgT&Rat#hbnAh93p3A{X2uN#zoo(eAEZ>Fr7;~k~T+rRbQ8MdpiLa+f6@n%atylRwU`oQ(JXb1(qAMM_vC"
        b"um*`KK*asAU4lnol^B8eO*?46Gm&Zu}i{iM_WBTci6yxA;z=8Q=^dx7cxeeg2Rq3a0?l6U3Kv*}!u;tvQLT$d=U<s;GwW(`qjJk;+U34"
        b"i;plLR}QqUZz*5peaW^EB)!6)c|q5dHQuVK)yb`ul6XLUUYf9sx!)$*U#4(WjD8v)EUKW=cyoZl?RZ7&^bFtH5vYF_uo3=&(smGMji)1"
        b"RCRy0F+HeM9BskUFHF;O9KIk|=|aF1(FZ7fs)U8721n*FIX5v^JB8^?ZoP_+H%XH7p3IY+=Luw$2jffY=-@WIBsbHbnA1xz6{HN!om>N"
        b">5VrmLg%nk;A2?Chz6iP(ns(!wo_7KZLWx&#CX`Am{a*H?lrqxI+-j<iz<YTD!8&UQXH2o>Ev>5bxy#=&5968tbGj7(ArUI_n%<twp|U"
        b"OrJtzP@Ebw?aM|O2lnU7Go!590d=q_2xA&*Kc{K4*x5=k6}mhtJfi)+9)jg4gcw?x`*yAO-B-FCkr(stVuI<n&nY8Yc3^>rARjV?io;v"
        b"2A+V)O7{2*(c%y>hen{xX`-{C4D{-YcW96r-Tl5XwPvi(>9UWS2M?LWzH*oX}mB_F<HwvCCbeX#{5SZ8OI>=RQbbj4TA%PPjyJI-2a3o"
        b">dT#txLx*kExQ5Z`y+0dlAAmlLsdH09>{ZQb1Ud1(gX!$Tw&eF^c6HL3Sb2`gSyUqedqBW*lu;vn3ajJ~s=*@8kAWq3O>GOyi7QaZhBM"
        b";(IS0Ig+23&vV1lhHM*&s`%V$4&pwxbFOO2x6Ly^-1yd@2(oQA$653~>N}3dXC{p8=)?~o6oS8$K^s&Fv9q*i!ejQ>mx3h5Qaw#i9un~"
        b"MCZ%~n3*w1-{a_EeaH$_j|H?!8SXvja$_F0#NB1rdJSOFoW-w*ipIT#8M1)Ozq}tv(g4{mK0{3>_94wRfCK&!x>`LNlT@V~^W6&++n`*"
        b"FDevg_uzN63)`+9?r0lgjHgmnV0htP%G=i9kNd@}!QiD%{!6!~Sn+h;5at3RMX7P=&ksOrfA;<aVJ_}*s&HEgM7@BNlQ1z1}r_SfX2v2"
        b"wxu4oStc<9e`Uf@P9NZY-e7i>w=AQOjX(CKZ_!D#=A+utP5(Wou9yB7&%DZy<2x`3<w-iU--Su1Do#=TObPt<+}}Ecl9RsxRZ;B?%Gbg"
        b"(P7S#f2oHVbY!Q0&TP%sSbT^FG?(tgX~QEvLtYZyGimWFk%VIik!84+l3nMK%XzI-wN=eE7^2>F0-Y)Cp_$aeQhWn+w#1nKoW|3QVtF?"
        b"r%Q!(X8R{sKSF~$s_w~Q)Ir7y%|!?1|0L&%TCr0)z*lK?&J9C&TW?GBl)S~8=f?6d)VxmW4Gp>f-0t7)#<!xK#&Ve#tu`^Mt|}RpA<Ag"
        b"6r0<}@GhANk0HNyjruBur?;og(B}d<l3XMzeQOFQL6gN|3K&Xr>3td+h9TpbPeeA@~X~IJlDd>!0zsDMk_@TYwCD2#Ec=|4S!{u5SGzS"
        b"-uv;`@api}N_S9fu&Qa=xY=wG3y-1S*enR?0=jT!4Z^oraQVjr0%MVgobNuOy1qu2TfXS*4@n`~MM7>jmv7iu3ZwpH##Eq+<#E=~F}r#"
        b"skULRxmNtlKghcDt=KKepy-BOZnLn-mx5vLtl@`J4i)t|{JUZLi;gJt^FiTTrg^kfU$<q|9gfeSMSigN-P-r8j74ao}Ck7qvjyQbq<Gk"
        b"Nm{I+Xul(IVC#(#fgn{C&dNGoD>-*;~1;4gi+gkhgnnE)EEOCnbaev3LhuA&&!~gD;ICqEt;xw@mLx8<9G?E29#6@>WaX1WThOmyEi00"
        b"3B*piHUCD%a>iJ23qFyGl1x^M5i?25UN^oAJ$ZiGtswy{iSdyve-C52?W6qaplc@_x2TEB*`VYuTc}IZ08^WOBtAEAXXi1lNr>+-;gWH"
        b"zO?I{lI4HTjX*9{hiGNRScBm-T<sRcq6dJaSTVG0?#!%RXa`Q48-f@($D#KP?+r%{=+ImnN{oa)}VHgdoHcVAZP$<`Pe20;O3++G}`fX"
        b"c<0N3KmJsB;?Q6H5|CQhM(DXbt{5u{~h6NsP!oHbS8EZP6n^yfk!y1mhdUhOr%)mIdK8j&E&GY$bEsHbs;m!}&NX^kvu$@=57+jx8Hb3"
        b"Cc2Jm79EkCfS>Lz?!7N(zLzL#I@7ARWfUmK%ov>0C~a|4(uPXD!^9+_LH>$Zt2n&S|bQ&H6uJNGZ=8^3NgDjAN;-coQZ7CEAAGJA!gpg"
        b"7c}fX~33GV_T?@1i2T;55pu$ZfU&VWi~P<r&y|My;N5YDJ_+XqeVM!={LUDZw{R4lmlMw&_$m{kW3!|P#x7=Jeq!w$de6fE*=WeoyinW"
        b"9U-s?48ehx`DQuJ)zrqLb~bdi6>hBwbcJ1P_?N*KGLR$X=mA;qU_~Ge$*fKQ44(HB-~w|C3Sp4*+SR}c<OAtt2uKqrQw3#-8Et_&#lS{"
        b"_sIZu6I-%^^bPKkyKkTN1Mz+H&md_2&Wxvj9HYr)$jJ4}n$~VxUO_fe<{OwfZ68Vwvw!ltJ^)@%knUJ>{XL4|3P8G$)p5+cecu}uE9;M"
        b"NvKw2amrNL1U$Or(Q3kT^p%W-bTr08U3YHb!8wnHGnOTNimQnYxjlG+Mrll`2{B4KP}nMlM?pp#|cG@i!TvUpRTx%3z8XXiwi;1fPo$w"
        b"^bMfn@I(En6_CQIgp8b$agjw&w5;X&E?#LA_@VlXjFggkxUZJ^jK&QHI24GX^Y%iXjL1470!U&XiX%vT^%1XLiRfMoJ;D?xq4WYA5V#W"
        b"sT0cFxKk8{RjYxfwn9ZRhm`8DlG~m4E1W>j0LJ3>sH&vE=$IH5-Gn+n#E<xB@&4y;P>$!<JjeMW6QPW@8yNWQH(<=crIT125CB7p^211"
        b"=}_?L&~;qbL=CIHF`aN!FIZ+Ps4gu9i%HR0kC<_?DUA)k()hABak>>wfy*MxD_2m>ZPcTe4i}v}H&P1lNeJh`2{U9G+bN?|nkgYqWQ&<"
        b"AEM*o<ielN~kSPlZ#Ea(~Wj4Yw_w_O7mD^c;O!~LA*w)<K%5k1kZWFj5InH5qZC!P3-Rj!>II07ZucuAd)8aTsL)~biP_VPodb8qM4du"
        b"kQioAIMspQv={~MhhN%gsvI!0898-w=L@G0dC&j9mum~4QSia2)7Q@o8>c19T7JP)R$f|qelu(w&#RB$Wnv8Ae~;3b=RxT7+MZNXT%_W"
        b"{9Wp)3(zX==&=8J=2NfV8dUxE-@~2G*$}Bu0;LBG`jO^yHd)RvajJcRC0G-R^9RDcJ^28%I=un08jHlmu_;G^+s-Wdx%g_O4chQ<`|^Y"
        b"X5N>p0ji6Xilnp+H+F#Kkv>u@FvDrEV+$otdc2AOKv(odB~;?MpA?;UPd^ADqeM1C51tB+=dl!KXJYoidF!X0o3Yiz}7|ZZW~NCW8?|0"
        b"Vze?CXP$&2IDP7Wr6Ble5c5_`R1c5!^+y_~OtVxj+nCf0C)MEcERo;(<f@D|CV89_HxImphdLe*m_SL~iP6VHwx@GFmG>!Z&WY>!WyiK"
        b"o@z<>=G^i4UM!)C>l;0HDXdSr5nNSK=_$JD&fij<7IV&K9SALxGD=$>R(f00VLxqSeQiQX?Spt2gS``KZVH}LrEIf?lvi~{n_nJJf7{g"
        b";C&|tf>fr}DJJ_#qO%yA@3^>)vQh?@J#AE=*Ga&+c7T@<$<5io}cXg3z|PNC7kLPWOSeFR#CAGjyfhuG)my;+6FYn%&@dP)c*)$^g0Rj"
        b"XI6Js<n3plA>7`e7{~%gMMz$doDwMXeqwSd|bR6{l7rT?!SHS8&Al(2~?AKz)4q9{2ZPI%<r2IAHhL<B4`yZrax?f)2mF{o>)&@&S(|2"
        b"EJL=0OzOqu(VJb6R>OyFtWiNkL=YRJ&|k+CpZ>h*9@ZW4YH<4uRKn!EXRGAUa?^~55W&oEtu-xKF+6)0u_OfMlu_e*dvuACDbm-M9k&0"
        b"jI@$0vCko!QQCAAU(QflA`L<TmAJXbI>AGP*yw;1MMBEoDzszBFhWv@49jqo7T!YKj*FNAO~Hf_o;a~$lYXNFN}SsH)6f0QXMwfm??3V"
        b"P>|c&hK?q<L6`r-LkKuD44G+W9Ra3-v6IQ}#(Kqn&aX{2>ab4%lcjDm8Gd((*P1+XSKxb=1&2;u{81YZtsGsw6kXupoiY*i1OKjmyz1F"
        b"!4#|Lfej$Av{3n4u$@8__*pVIPv!ty@g_rzpQ1rN{rlZ~yvF!g@GFdzOi{7<e=j{nKk$?4xU4rG3gIFRSra3KGl1PAh;@qeItzUFZ2Uv"
        b"sreb({jitQzzBL4G%G!cJ$vF=FTWm7+P_Ch7}pmDWl5=eDw@g3#m)W~-{{qq4O!ztWS`fwpni^{=F$4_syb2)jMTNhUUduXP$rMdw1r4"
        b"@CSp9`aP^Vlb6Mcxq6;3`G8+RC@D?F@@QN5L`DXZ;nqdCzBDCmlN;N<F_ckL-`HLZ%=u1_|_0dvEKie?VZrt2WkR>R8e|iYtBnCZ(>>m"
        b"Yi$DDnEgdF)j3Zc=+YCv)8~MEb@qlb?=7tDt&pQYma$b61XvCvA1WUH>WhQzI<~M#!m~9c@NXxFfO1Ew(Ft<C><D=)C$`Ea2RG~<xHL>"
        b"w^)U&Jiw&6>AsLlS3}wY)QMqJox~b4`aHFOf&<vh{Lf<L|&+qVdLIqWJyk98*R+<gm>`*7m#->_1D*%ZCQIoN<L@0<LQ9!e%Q18XM7*%"
        b"6A0EfNzl#Q7WP))&5DlP@&x@gP`_DepktHv)<<xI|Ob&dFC3(+V|-dm~|P+hGHuac0!iBhIP1g7LKhLBeM{i@pUhN(?U(7r5}c~<CPr6"
        b"P6zCQAi<v8rQz*OB_iAzm`KHGvW6l<O9wtA1+BI3{ESTa7QJpMV|NTaxsh){^hjqIgY*g4VwbKUDxSsL5sSRaaEw<!@5;8~@ufrhsgAr"
        b"UNh6q^M}}3A6@cv=F7oVBAFY^9~0iJ*tpC68s&zGuyKw332~g54r~e6pv&oR$>-BJ-!mbFR%R}#}Q%pQy)vFTj@F}w7D1QKmEi3gHnHD"
        b"g)3kR74gGo)bsYv!)^y>Mazk!#_rD@Eo~Hnk}X7=lolt?L!$8$e2krQhNX&@Ow19ImD~>j%IZ2J2o(@LGB^sM-|A!7n<g##XJmz>{+oI"
        b"~e|WZu+Rj3WFt`|}ykIx-sr>Nrcl1l1%<V7gg;k%!2_E+D!BKh$5gE|q)ZU>XLFpZ_2h`8}K(ya7-vJ0-K;YR|W9_MtfZ&oY{FfN8y37"
        b"Q^*nm}%KQoxF8KTUD1inRPV)<5VWYQ<txk>lwicrxed<&KvF6p9lDQVk&^2(O$%ETv(zSaVQoTE^zwJ**}Wy>%o>tiD1g^ZI=o~E4S5D"
        b"oBflG@Tu=_Iwa4=h06GL&3-lE(v(^Y?xmJug6j!EyrHAqlFfY9bESgxK~r;_`|U5p}-hu|@!=%5fLoljoW7Ni);aY~j@T5lg9SDwmEXx"
        b"pcIwCXqV2@m9J36KzP0lN>-{JAlbL>xk@upcz?1ZRzh8RV0;Dpr4?+QM67>1&x141&-m)(;&P7mTrNSN3%EM>;Y+LB&LlS!x^9orxt9Q"
        b"dR{5)nP}KzwoK=}sqMNNmgloB^ex&6D=S9oqT!KPZgZcZmLp+_6S-#FC;_5q`3~PfCxpVrio8&NcF~nXfo+s$e|Xxg7C%E#qPho04QB1"
        b"~_o%=+BxqySE2uV(9nGN$q&z%n*dAXI;dbC9FrEj*tI6|--j1E}LDZSLYa&(ztdHoSI4qytMRe(F1CD+&hm$CthkVi2WcEZJBia*-|B2"
        b"By0MU#0n~+>SCk5XkAM`?~9=)fQBOjEknXHP|Mn|B`>B{|ZP*|Yy$N6HQ-JsvuipcK`xE`|I%~ti!_v%#L=eg5G9=6k*qS>pV;B+`xxN"
        b"E?6Q;AJLdTw|yInGg4iid5fOD{{`!&*8&S=6q@az>YJ>|J)krS*fzJs^xl{*hL^MJkd2wdD+s2A=B7^`JJl=KauYT15E3t0-AtcT+LC#"
        b")trkD|{MTUa?w|by=WCvIS1^F)QqnMKmky;8V7=2yxJ`wlv7b5jZ{fjp|<LwRer)HI0L5tL9)o2tb-(mfj82tM%%6SnU7mq$M*{OcW)p"
        b"uF*FlWioNUQtkmMS*0a0zBo9bOpZG?D&8q@#3qS+2`I6lXk`oJw$|5sv=_CUp^XB~5ij4!QsQtlO3)|O+uozyR@hEtI*p7>BN7VnshNz"
        b"~imAL3x?<7+%2!O0#3ZXEmcaCHu9@UQl?vQt15J~LvKl*jq}tS}{5>(peABf5=yWRmW!d>jxj|OnAJrUm47q6JKtr-^$Qe--n>gq8bxs"
        b"tFEJPl1y*Qo{L~X(KD*YGJ&;NbAoLC;wml1)7SdFBNZ0Y?h0hRto92nu4T%V$^7QtT!($XWKNh@256Y_3K0qAg6Dd?XRWlnLa$}m5YYE"
        b"F<wwU%AWH_J6#vn2Ca6kCv*|1PSb_3tbiU7jWL3v&e*vo<Fmj@DAkO%tP_Zb954#F#2cE!Thh8ziZ-?Xndw19;M;tL2Q1c2(Cs?XP+IL"
        b"LF-y@EFv5yo@L}gI}Ni|5HZ%Y?UxfEUTlxyHY6k{QS65`0Gku_m#CguX&hc=mxz@>w6!n?j0_h>tnCO;$MiZOy9zkILO4Dbfs(an5}h5"
        b"Qk0(^O(8O^><YDmtAdN&Qj3fcr9}@vZgh3Edy|iwH$}5D^&rQ(8hc}E6I2kyEhRG^E^d%jF=)ty7Tp}#sOV1qC~PpSZV>WbC}Ouyf}KN"
        b"V-b^s?#5?zI+?o(etGu(L4guOzQh@AS9eAeXJ{>BZ4Xbxp6U!7Lg}}Q+j^Ro{!jYXZZgEGMWjj&rf*PyDF`H$|#)vZACEut2%Y?mIrgB"
        b"6o^U~6bYU95oMtQyqmoB)%2rnJLM(cIP1&rOK3EiYs&BP|JIi`-WAXF8t>vU9SY_oPHyAB}l2V?tj-fZ<q<vFz6t0~9`hhC2{cM&H$bI"
        b"DA6=fRkJ5vA8Es#;|!(sDL&7C|z?Fy{U`_}(3MS`j!Gj~#iG?bf9|S{&KyiQfqu%PL^s0UNWSF^XH*5E}HfYzXBRt#3mxV;E8spwWj^1"
        b"u+&ghX`auE4h}wCtYgePIK!14M*x6&-QOiagl-e=_9@4I80`STqzSKeUmgK8`~~$Vr@Gl+?e(<-ei<GL7PjyOZtl~6F@Fa@9ET$8EN|r"
        b"0ToD}$miw$--4yPEk{SR-z-y^(nvQ$#481Ah8>Q5wH6RW^YPV$&~3A4I?Pn=U<V@m;5oXP{U32HZ)lt}DNx&DCV@tVbuE1}y|RuuF4_&"
        b"tXIu&4sBf;<e%0UJS80FU^Fc<-ST*AKX)>&e-Fx;Nm%u}p&&$~#R22RvSDT+c);o{%>y>SU;Wuh@y<Y8x1rA%M$1C6v%<6UzSH(wTgZ!"
        b"CQ@heCDu4B%Lyj9lYKe|32X?0<1^P{Q7{OsENmq+{hW7WRFB@gwk`~V<_IAXbDmtWXg6-abU6MQ2)`e>z*<@;{~Kcj?GmgKl@@Vhk9t&"
        b"rIpR(lBNlkbGhr0p(x#rNNYA|q~^QY79zynX5(rA9I`8v_^E+UEP{X6|9DLJ0qU<Tx*L_g@6~2N2*v0AdaFeiI;GWLiRYr{s0MCO35ST"
        b"A?5u-k%<7KbjySV#4kt#d?ByfrJc^G%f2IQNeiTwnEaEZom8u7sQe*LJNerpj3PBE2op?63vYy>Izf?DYh~Ru2_2UypPm%k7p8DcFr8O"
        b"MZ@${)NR79k4{_1;zSiN(Y!Cp_)yPN3l?S?j+eE0)kKt$RT`DlI3=<8QCX~`u~?(QX=QKfQt>Nm(`alOZB21ryDu~mjh`Nyik^=bw+;G"
        b"?si=LD&&gs`x+act_yL<yInHryGdifvC~M{gnmGKzW)#B?>b7JdH&n87{W{ivkLKCocw-JJA3++ghxE6+@6b2jJmS|LZyvG}h}tEDT#V"
        b"Z#grQ#BCXa^AG9gF9gSXKzYp4^kZkRy&`SNt^vq!!(P&l8SY&77qu!BnJ$S=s*hPHvBrtpPYE?}Kcnax^oa0-|;DgFj-NR+fd+1DfsxN"
        b"B9RY>OG)06RLoztDjch;FL1@`s8rn)~5{QuXTx*!1NE`u)8SE5b(!q=>PR5<G-9X-Kc>#86tG%^W}LXu}IW6+?Oqn=fqEG|xT4-0%uQ8"
        b"nSEhlfrFvX~-`5KhpVc9ux(wqL3nbR_0m^5|o9MgI`S1teKKBkHDm$f9YX80Bv{`Nf3QW>KjYDUC*^r?M2@r?#Y9oIaOIE=(OW69@_Fz"
        b"K-syug&p9wR+b#vY#g3V7(=eCbpapAD`-xzr|pbnwOR+Gp#ZfU?x5BWa^H<MLoa6Pq6*MgivJpgoBQ4tpCCpnJ2^aJ!F+kVAelsqR;=@"
        b"-+`DHjJ>0YmBu|s@Xmu_F!_07+QxO|Am=PhAAc0t7(fegWhw_C#FjojrV`CCt(d2dNQnzTPe)4XE{@H8i;CJjE`nSXDc&N+6F7j2KVz>"
        b"FPU(nC^1<AdBY!@Wo{5@_#ayG0bH*qB<Xzp%X9DxF*6W{gQ;s`{d13iHl(#zGLLmR?$Y?6gr8`Q0&G}$V(a%l|6WEr-DtY!I$5DB9=Wr"
        b"HKVGY#IoGZ9{fw=%HVaAwR^h+2H&h`(_>IpPC%%2)();fo+zs{$5x3KIp{i<S2!?&ZqII*vh1Ms3RY1YAQ|<^z<KB}wUqfM;6xx}>nW#"
        b"@c`*uawk=AfpPwBb7U{b&l-unfsO<(FAagmVwx>roKY$cG)p=Myen(wqCL4j^zna%Xb-xC~CQRZvK7O3iZih&2v{QaZrZF%z`2o7A7hN"
        b"uRLmVOd%{W<ZlF!cybk<a0>|jRe6|B4FtjsU)rS78lVJA%h>d0>v!**N#Mw4X=_y>9^cDAf)nF6t*9p1r-?|7lLN7#4oONz8N+&T@?^0"
        b"|iSwWX*+hY7kvA6}o=KUXjyh5*ixQ#txH8wu_E~0^CBN2Mph^jkCY0t<!?^1Z5+0dOIvrI!Jx=0dtz=lS;UkzdQAwlR$g=OV?)#ky{?D"
        b"e|htVX<T)N)!M>3{T=6OVx7pj8G-{wUk=gNf_>r&fx(0k9JVEK%@FRIa`uJHaZTL-~9F4a6QwM^p3^r+FNo)flEd6hVH-x;!r=22d(Od"
        b"bzXohRT)+Konlu=c=?&6@PNjq?W;vZZY(=ir{AWfY}~0!QY$YJF14KCxVds*SH%@H(Q9iN3+PQH9Y$KkC>g6tG1$d$2ZXgSAOzKyAEwG"
        b"a(PwCW`Op^<UL@%n&T_m%xC+0Vb^ap%bBs_L3?*U9|)Bb6Ui?km!hQu4-exEFFv!wjr0Mqi+TENoB0aLjCyl?ax)(Apv^NxQUKncrN(^"
        b"Sy*172y|c0JeqvqnIl1=8j!_$beUn!yNzW!rBB3uqRO7ys^W_+Mj}-}#o(626F~Af?=*!~`it<Ax&&V8Tt{1=U13saVU=4tIrc|jjE+}"
        b"7RsMyLJ;sV4Ss#@)(K>Z0t;DuI6kYk-z7$=xMG=SkY1F52Hc$6R6lk|)P{vjlBT|#5%5Q`W?ks(hU<V_yMp9l-HXk<c^fBq*3B6dyfa|"
        b"PJ%PS>4b&1a9RSC5=Bum+bnOd%1*86v3!IhbtdDdlbC#xLfDri-C<%UP42mM4HY&qgt7fp%wJyoRdFQueIP{w8|1aisar_#_+wIpsi%o"
        b"}fI@&U;tqv0jV;?eNE@F0Ldb>{W=6f#z$HMtW^R3%r$Rybl(9k3AP4nqcN1|>hmf&0+0ZTbF=*MqlFd*DxyT!d7GvCCNhn;^_8od2rZf"
        b"rJ&j6tN92MI+`vb0L^tGI2^<#zMV{bFi8ps?LhdKkOPstio_#E>>}N@!&AU65P>IoI>CWfkp^;gOyPDA_vkTzz#u!U9u>5HBZ7Teo@VR"
        b">rvkbT5XaruMC^2N~QUY08|{>AZ*bLITjbeO*1ZDVpOPIHbL#OSe-}&OM_i23*d@(hL7;rzE-_*8!4=+b)Ls>_f{47jyps;<@^nBUfJ_"
        b"=Di^WkSzOcfiGZpnTTR%W=ywzD2yZE*E@V5(P7BCK-k|=O{Ylr3>#SGnCcVF%@#;0>1^trOGG6j6+j~B@V~O!_KET=IY_M*J8Y}B36Wc"
        b"n9oN*CiT;~b20019sc|vcL*5kxZC;{83y?VZCuZhLFx}XO_awyzI<^zFk{WO{{s5M7Bk)>ryWxY`{FA+>H`s8jWGU}(If!_afzC5Y?Gw"
        b"q&qxst&9Y97TF7|Rrh5^{W#mlBnhY+R2P`#(K2N~vV%9~h@NHv-c44~$bPW0g0JR4z{%J*q{DW17$(`a5aBqKr`FWXDP&A{eYtnBiZrU"
        b"a72EmSgQSZ`lvFREGFmEa--3%P0Fl%(~MO`^8LPQjIkVyu82?x=-R1_+4?>;AFx^CGOk0q)UmXPJemOG}v5r%bWG0ND$eG1o=w-W2#Jw"
        b"=dMtpCgv>oH;GGXN=)L?W$(5|<|2%7{IXZ-I@~<Xj0)|_TyAW+9<{xw@1pIaF5L7phI|#W^<}=-`9H5?_Ev$HX#}}|^GbmKKB=O`^4Bu"
        b"hBo~Ui2q9RtX!#x<sT@a^Pd#_Zl9L;+n2yLJD;95KiDZ~cODX4mx*W*Uy1H*{5+ZvjSGE?9O27HC(>l2QfP=b4eCFb2jIR-I+AkpY{L;"
        b"$)v2A@csF$-;Y5XLDJQX$1jVf-^*fYtDVgaKWY|s3YSRWj9M;vAM#8<uKT;w!V5=gr(OGH_o{H|uR1u-wveKx0&Dc;R(G#sFfQY;cIQ~"
        b"gZK8~cQ^6|?CBmiegqUy#G!XUZSka?&i(u|@Lv4cA;y&3T5qIsWDhZ;B_E!$aS4s2#<Dxy^%L->^KRYDa0%7HcZ%ftah?<=`wBn`m1~e"
        b"2iJ(V@^?sNG)uN*av2mLi&SLijW1RZ_W*+Ql=&)CYM8>%B<D<yd|W=9tMDImkk5sEDj%Jl7^~`Rg)48tvg9Gd$k<XCBki)_j8Lpng27b"
        b"kukxXj0y*D^Bh&HE%yE0K9?sl-2GR6-+SMa1|QpA_q5!J|4Ng7sWj=uY8Puk#gzbPEwM=PP$HL-*ys<+oZ<?;Qi$~OcMFkT{`U!yUcOU"
        b"^^zuDIq?aN@`nvGw<#&ZgFMpHp=*5Lc-w*)3oJ|uvJsE!SZpqKfZNv4Lj3EgWbLTWcIu2ugl6WNAkM%=|_h*IHEZ_Ae*dXl_9g$>jF)@"
        b"JSI&3i5JWiYNcb5`19g;7)_7!EWV)!UPBy1sCUS)EVK(k5CV#`rgM!lJ=WV6wI3=>ri$bW61ZKSGF=^W*A$%jw8mIsSYVD%7zDH=5LR-"
        b"b8S*%*2SRo8I{&a<@WTsFV^_hccEks#d^l79Z}*DO9ZdUU`{yWpgbIQIIaz`l=IWWUeN=aEr1pT+0xxZic8wfdX#plZE1V^NokjkG>%Y"
        b"Y5XsKh9d^*F_z#n__#fT7}jYmG(Mo#jz_2)4Z8-f`zSkPF!xJ1dq#Ss^p`DHM;V6vE&cs2{(6EA4fei`>dH3OAKx)v6hp5{B`+l4~@Yg"
        b"tCXrwxhj=vy3-)c*C%D8RGNcXVQ^N@U|T#bTigxw^a4k<n38)D49E<nPzi+Z%TWv-8Sas|Afiai0xi9kl^>^YE9bqyF9RbJ0tinw%cy$"
        b"YZB{m12<(_jnc+tm@z|0c^yzH*a!_}}8HE>dgYTEWePMLn+vpiqx>%meuP`dkMPuPkhmI}cM4ER+)YlTQC6w3L%_W&5L0d`Y+{bK}x_p"
        b"-2cCb0*z4Qq#%oGYe*eF965lrogL~%VR=%H!1@2r1661o@)u5cP3@G;tkydOEInw?Q3R)l@DVryIvr7ZKmimahNprNh(6@lY=*tl(zDk"
        b"c-;)x~7$)lyr3fX;C>-^lRh4X_+emdh}`F0>Aj4c$1YW0bLSS=SRpF1bm3n`C%#r1N)@Jg&}F{|S!A)!?$9pm<!JF8x<iJgyEseU;)7#"
        b"JJ~7o|X8(G&Ww!2=@UZ$kp?0(MoBeyZdLUA@<$yfGDDtlT+wqCQkSxz08$#(Lt1_8MR)pjRJ=-^r~bo<bOrYM|k<yvrb0S6y=1c(dD@|"
        b"R^J>p)EKwwA*-C7E4t}-40eM2SU{zYJmSu<QBm?2M(TqhCpx;sxBb>DYQAoh)p)SaMk*FtV4+GcCL+W%Khz~l?SRS0Fn6`I$_jM<2-43"
        b"Vs8~q(y6{_cF}*FE6ZyeyWk)p*)09+BCRF#9jrYdKYz9SRD^@I|o|S3L)7kIeqq9w_mD)?G-ZpemISi}W)R2&{+`SeOkpd5vXcP?QOB8"
        b"G2FJKMG54p}uUrl||@$N0kl*Wz6ru6ZWU9hqi?lj2U5=~GoVczgBq6GO05N%#)%YufUl@B93DHLWI%cKw7Hb=FSh!du)#<m=t<R}4Wg1"
        b"kxy(fG<4&UjnqL&_QxNjh$AUi{~Ld$OgqE(DMQATfaX8f@d!;?i-Rd*#dNF<o0=462ZF+ip)f-7$6H3(Mh$l5u_F0m-2`B`_k~6se?E#"
        b")I2IgY)<{^)ey^nE~mV@x3*68Bi9&5DSt5eJv_5NsT(FVPdSP<OLwo;sOKmX)YPQUS7=Gp<q%RBU|~<SNIL$Jt$dVcmR1<qB!M1ZVF)M"
        b"UV9K>sN1oarB4nqAC1E|jY<3-+uz)5-gNrMdcssy|9~;L`6M9_8czihRL$XsFdR<#vbhP#g*uQlUreQQ(2{VuWNvWtG#eKLW2+@?#KhX"
        b"7ql*o2Xv5o)e)Cne<K?vWPpf3+7wtYIF@rC`<3#4|qSN9yZGRyL@}-gAhJ>-E5dHv0XtMI>kXmJ%K|k9(0_#Y1H0b4fev1eO`AooaaD6"
        b"pwUh1wPIOuekkn~|*b(PhYt+GmR8pG1%DA)fg*Zq`o-R=5EmFxaG4Y}L(zZ!BM(~!H}9>5FlaZDI0{+aX9C~_7H|IR;S?e2ElJaD!er("
        b"%E=0}QU61~tyIssV$*K@GN|-x{;Dy_$F7XcwbYuP|(*QM98$E{J>u#ioi-g{+p#`qWGNj$n-#w%g5^2LZ+2HpH+?F@aPvlvzvhQHo+sp"
        b"`2ljf;5Ls-5X(&iIoc<h`|<{q@yP$Oq8hsA-w=Q2iZNwH_%v}LZh_SfxwTg)qAb#fcLcF0Z+euO|M+V`N36u?p!ZVd(2zA70YA@43%-5"
        b"R-Bc|fDS5!=4voQ&64?1h7PXi@*X}+#etFEsUC4nD%p%hGif>GP|;NWC}jrcz1#f_gqJU+x8Sn&KSpo4JXyY55-65vz%c<bk?&7d+lUM"
        b"GK=p6>2$9rui9#fO1c(0dg#DcrzP4;$GgZHTsXQgcb}V!A4Ety?8<pOKM8J7<R8oLk(<NJ8nXF5Za~VEtdR02?tA<xAqjejdN~V)7W74"
        b"4POj|p#qNQ!(QzF-S?xP>0tpUKS9^z9^j6nSUraBY+1%C}>ygaWBi6BD$xI7(|VD-)9D)OJd(-A-!ZxN#B*r)*IW81y5A(H{%&ibov0r"
        b"G0Zr0G`e#`xSAL?+wHekZ6{xvM*^C4KK5{j2ZhxUzy98;3`RyZqoD;~lq8Iy4`3t^3RM*T>&qy9|Yy{c6X*x7%rQx0zBEALeQO^$_%LB"
        b"|W^}AQ22X^5p}#!%Y24R#^kqVYSH!D@kwu&X*KV@$lVm2GYgf_GVB~I#p_^G5s9h7So+h%EM@zp7Wcbt%`5Z-^mY>^MY<ABlg+x6iA=5"
        b"1EHN6HP}pt*#Z6}VIDzx-5@)y#N6~RF+qXgsM1J`a?#_7s6?XnLr|i1Lu1KSxq&gXJnn8~C}S&)Zvi@$Xt%6E65xJm34I+;ul=MxX)B}"
        b"0)$j+|npPM?p}6*nRqdbC4#7NqHDp9P&<j;@l&a67*dN*MT&d`enY%KQr?QPDGyING6w0LtXa(7zW+?Kh?TOujb4Ek52!3~4x#~(Q=r_"
        b"AM|GrT}F^pL$bI%{Cr)Qt?$9<t4BH;HcH65rBQq}>bc6YyBLD!nQSQ#}-;7*oZ1Mz}D*A^rTesp^5ss>mft3KwhW)54yam{3O^i@#cpe"
        b"zjkx$MkH#i4lX>xsq!D>><++MO%~u;=Ro&2Cir8J-sP?#y>B^*HS1W_<jglJI^YAWj`EvHu}RTh42(>m;=9AQ3hCjt~#KUzYw{@h35T)"
        b"+SzP(-i=2+s6sHrM-h1t1r9TYp9a;Cah9f+QD8S>~~q}hg#pWRRV!uh(`g`uM<$_v)M^NU>wIgtdBS8@ldP?$D7mfyz&^Bu0$vZqm6o$"
        b"JQg5Ym)$|(m*4NBF2_3jF&}j~`tgtWs9$!+*HkaQ_zi=(M&eIS+7?CuGvP>g*tY}5X!hSZJhL6GC1__@n*&;xd+#lv3F&9t2fmfdjEPC"
        b"NOt^Wn%@b{$V1ETQH(Np|#Zf`?OOEmDBS15=P)~|xW}v;8W+swHwgvSvyQr60kTI^K>F}Kd=z%PhZvmcr_@2EF_xVr*lBtRTvBv@6VPp"
        b"DEri)@K7|A*hy04RNr*LAY-`1*y)Ww+e8`YzbvpE{aGAJKLwZpMX^P3=CW(}@p5$O+Fh?{aETPUW)M4EhO#tN666V8&;shr?TS`|qo{E"
        b"|U0j%GI!Uhz@ojtK!a8w7n*@UEXtlpv!)n+gru)W)ic0BwL#tt?o%+c!*C3vBfTsc6~$w({2O33waL^FlN7F7ZKEAP1XlqIE<8nuL7a?"
        b"qaf+5hWd2GZM%Yp-x5eLOf*{qpZqcoH2QIM#cLgZ@M$z&KgvcKr}0mOoGH<FQ+usftObHh~Y3Yh%UR^=BWnFQ2qnB0a<6vs%<fwEC@Q_"
        b"EOBnM4Uo?@dJg;F8M4l2^j7kL{Y=Vp*J7)^%A##QvS^7TTpHhOY`aHF(uUGDJ`xeu(x^C{x@&NYfgqShxCaBy@32DfC6w&kJwo&qT<z3"
        b"nMadTklq6(doRbBhCr3U064*B@4shI%15#EWfFQkW4Kp%_wbqXH+#Pu~K@4T=mDG;9y}o=(lvLy}-z6f4iJ$uCvNvYSJH)QO47?__x;M"
        b"j&FFaZUNL(1#3Vy?LCx-J_p*0l2;n<BSp^Y8A;h}}0H~8M`C(%v5?5*yW*hxCV;t69Lt#M@?n_9O98#22v77bT6bEW9(1~`i1iw9mK#F"
        b"D96&1LUwTut<_N8<}MB+>f4JdUOLvaI|o#S2QPv%0Tbf#g#}8TB%ewnh6w(}PsGFt<;f{AF|b)nvB6s5}D3aeZsz#DoQUVQoStB8>Gf8"
        b"2iafe$hqxvQJ&wg-4AYWyg(eS=~RL-}YA<Jm~_3lauvsptY)olWKZLWcS#T<^_7K?CVnJ9s>K{0Pk~Np%1g=BaCPyu34CJgjYS~D}pMN"
        b"t>~c&mDcpL6cG1URo?U!3B?-k!@ssxLT|RFcz;iWR9v?tMXjmvA#Q&)6vH%aV>vM{o*LayX~oT-AjAW83rcjO85pBPV?i;tc3uryMm^<"
        b"sdNjY!!}cMSY^(Xu2xf1z4Vg3zXLPF;%ot3iXyIv|D=~Jt>9T4T(w$bDONn8*L$FlGw|-Rahy#k=2!sB%)<ra;Yh%Zd=&X<PSLZE%Liu"
        b"3Q3%N!z8P_uW;<jd1K^hx6(z#Y^(#K3p&Ur{zUIK?Qxf~33Vrc2)?miA(7}&y%<1Y5TkdgSjOL^E1Sy&%@_=DBThf)uD!VC)mKy8BiqG"
        b"VaLee}}V{$?<OmA1%hnhEl|%Wp^~$nUOyiDH7Bi%lPYg-%DU)PNH_JWy)D7sq!hHCzs6^ul3ao{YU(FpSy`e7bCZSc@mUK$|_}x}cuWT"
        b"RuyIAOB0>|9y(2vDcHDsM8Vei%K{E-I0g4E$_==XOw}=z>l>EP0Gh}+-oK1!HhN{HHg(rHNP#tI(?<X`6H3-er2_SY3;X<_*=(ovL2XE"
        b"rwL2M*0D8jb=^v)**wq5R-NFb{1cztUaM4iQf2Zs%1j&N)$NTTrdyc6z7L(v3j10reM|fGeOmv&zKi{<^STYi@H+|Di=1Iceye_J!Kq$"
        b"W(yfuK*)EJ~o$KwhC?$2}SDF*V^{8W8gHcq*tFOf`S_rXC(V%%iwU#2-+D>Q1A{H=X({DYEf{Mg)(h9I8qEky<am_xI&xF!OYEiq1K?l"
        b"&zN<r%IH(X)l40$MqsH(pSWM0$iR}U2MmSD*<I&C6eHGN7t4sq?n-DwflmoOrGqu0x&USE|1dW)7=8VG!;myL!IC;$Y?s(k7ZY&;{EcW"
        b"}kcNYE^RZY07=MMwB~0W5+HYssc?cPdTVMts@OnZ>|z>|il~b7?R_LIHrzKdKy{W1~ttC7>@PbIg?|`HJ;Zlt&3Z)*{mbS)a!2H!twid"
        b"-`w<0M`@??eggVC6C^Kom;-D@%3%0df#%H0R%5EH#^dRVlZw_`qV<rd%3PoEw9wC!M=r8kX+GT1z=HQ`{ac!m$jk4mgc-M<X8*9AfBSL"
        b"*1n_<%a*a@<17!#5k++OxwDjW96}%EIcf_u)a`7vEmr(^Hl#Y;`w*r>HYp`ZrDfbEBhFGMk)6H7q=|}wZkgA^Q8eMRR?Lh?6^%?EL7<@"
        b"7*<S+@Zv49~l?37f<p2!RSYGg4_69kPfEUO-#@3x9@uIlo0Cb*{;J}>+VT2<>QW1QCREYIpLNkm8vJt_kG#bda(P)I%fpI_;3pf%i2Rt"
        b"jKH6%lj)$MXDi2`%Z<AP4#r(CU&NjBjZvrA7G`OmD~v$T2ctmJGmITiWYZsYnukZ$QHr)v3LL>0`TRS6XttM8sj!Do3^D8EaW^5?jW_A"
        b"|0%hx6uO02rV2y5)phRf*j~oJc=Q&kb@#Eowhyu4pk^Py}CQi1yjln)Gv*{bXq<Cub?=^(T<tK6jn9n3vuksfpS<GePrp6TW$Fy)ppV2"
        b"2%u*&xA2so|Y}8MupEvTpi2+E%mp4E=y;w6eiUPfJ=F*D1dSv`sJY2nin-;GUX}KoqOGerNrgv7xbea!;EzmW(+Y!;4tucBw@zxnFufL"
        b"bxYy&SdIo$`z5L`E-gdq@A9jGZ$rZ#ja#(b0kg4K8T=#{c^Ct2=)=xWBJv==rp7~Bv;RcDg-S%1P<7JZbbaxngnKEPA1?ZaQ-eH2d>r#"
        b"t{VV~raA&SsHLAH!iTMO@R?U9;CEE#mRq1>c*U=odMCffxX+}_y>~Q?a{?CaS(@G~8ejt~#w%<`6$VA@J;aXyFPofl38hJmFjOK}#Ka~"
        b"FADX)lmYfjN?tf6Hmrii(cg?Lcm_WBO^G=SBhCy(zCj^KO+p3R$*5yMo>IphpYaI{D(F&{uBVCE1A;L`j6r%X5@+#M;*e1Zi+T<kFHVI"
        b"2$b6&&wi?(6LoVFyKpucZqX612;W5v)cSePn3Ge$-S1W0YG9q>*cBOXJouN#U2L3TvBP%FL#MPbxy*l28TYpjp)6>~YiV2ydH=_&pSIn"
        b"Fkbcm8hIMCkPR)5LrS2N}@kuZZmYmtYpu5Fy&G`>d~stmF-8F6KBKUjuw+CGB+E&R5mZQ$xE~fi3Tq?gSDb^^_qTV-h)WrUmfd9kAxSS"
        b"F={abNjXMrp*a%$BxA*LS9WVGOFzY`Ze7#m8?WL#R?S7mI97U7k)aZZX~&rPP=iPu5a*-m>ZohC5w$xjs!Bvh6h;>-92{NTGP%;#!=8`"
        b"pl8cNqoz|ohW++vXa~-)<k+pAIrZ|qkN{uGK4(v@?P8E7LsL+py(H+lKHTJ&YT(6!RHLVbiX~@J#)LQc0{j8Z&T1(=48Syk{%02GCO?N"
        b"={O(esZyjy9KrYp;6r+{Bvlu=H*-{N)icc}zijz=?ExihObqV4n^(m?|0zd}Jc9@jk+V+H!AF%XPjEDVGgk2gza!#*zGMMyZB&to&jD@"
        b"OF<Dj0}Y#*lOzv_-Ap5y2eKMZqsx(c&8=T_=y(7s1~v^v|Jzg8?63%x$)S1MgotX1{E(Fbv+cI8haw4<4plJcBcZl~RtjX=$Z$m-;*&D"
        b"9nkKR8wGc4H7Th$*xZHJ`@N05RUN(jr`qOf_$U@_Zg)!)v!j{!8?%>-{znE+$RMSSVGP2pR5K^cIEOJ?qN9fbMe-r+GFRkIYomE9r2=4"
        b"?SCw7BI~}K%8@<IQw9UGMqC8D%QlmJ?q}5i<<O(cQ?^;K+FOf$>hv?vT%2Rrf;)3k{k}ZJ0P1K%Ojivty|uJH+;E6dc$f|`7j;n6JnhR"
        b"@$T&N~q5tS!-?`7u5rJ~CxC%vt*;s|da00){l}GTKFj*q_Z5iqn`o<XkpUcT)$aTA-w9)?HQr)!pg8O4<ML<uHn2@<9NRk8Gh&|Z&f?;"
        b"Xq)g6D<mc7#<MM#x#%B6TlU}sERNOea3Oy(rMh$4%C3#(9JJMDEG`2)ix2L4Iw9EHw`_c|^HhAAhfI<|zcf54l6lHhTl3%QtsL+Muafw"
        b"zTzaN4^B^@nJvCoA5+PD2Ic-|D<bYsx&`6c;n>Nhzp_nR?ng(=Qct=2Xy`GS-wc;!BznPpTC223ys66w45CG6jRL@yA&9o?h<<&J~Og0"
        b"!YpE%A`^e^vgm<*Y(Si>yEay#2fiG%v!ZUH%^{e)Qyu}MBO;K3moo+s#8$-%zoHiq{a)Sc6*z`mfwQaQb5k$vtNfSpWr>TS2NWxB4<Vo"
        b"Hr&64H8!F8%gMw5|KO-ROj(U}NOCe<Kn*07m=(N=D|YHz#^kapP!!4NZ97$>HVT|Ha67gR#X^alPFH11szIPisUrRNVhKPReS~V+rue}"
        b"kh~LnWk$Pn`6p5)oL=Yx1V97zRifT&a1$;i7(W$mM(bAJId|7^~twf&NY$md_&=^6t*8;)V#gY^Y22IR%;T+C3dVYTy3dg(hczw7=0rg"
        b"q>03f~<U@jWl$g_@7i$Dmi{6X;GNl5<+c6o`(UZh7}%=oQG#K-6C5l(M0kM<FoDQT4GaZ_2KTE&~^E-9LSE|<Mo4g{1yV>8qPpwXmi%o"
        b"=)O54PkiH%k04Viu$^Hw;;7_HL++!0ZCb2g^8s5<E(ET=qnm?=~hv=B0_Gp#xl~A{a1u+-qX*7YnEH)B-<{+yzR@p!5XZ1li@wrh6(Tb"
        b"5qw>U2Z;EH!U~XnXG)jHHfA(ADm}HrrX5kTU{P3rge@5g0xVRMhx+<W)LC|VqkALDC-Uum0%d%jeZN_#(f*%(DDNcO-zC_iY~O8ZgOEQ"
        b"8k|^LCDS{$yp)6HLy<u&h5?ktx8hU?Hl>X}G#}q>q4T02{hvXi#$^i8sBwArA!=Nnc@;G-&%93}XG4-XGaVx)q~u2O@FzQODjKU{LaSN"
        b"Pmcjw$yrpgV;ZX<rcR+Cl2+FGlz<Z!M+hm|ygLPb`bPe6P9Ci8iO~{>P|JUCF?r>O-lU9cEj5=Wj+xA~WdoJdJ@k7X-%V{n45E#zNf*s"
        b"~cr<p`3{TrFx$hr{wQ+=drek#W~l&~N7HB{TuG8rh}jsGRnOj%O5@@ZSvYQ+T*UH)YCg`jHI#B1x6Ux=(LMmv?8piqGv4PhY6g$cIf%X"
        b"HREaWh0sdFn1Q5Nh~0&I)xryUI>`53ik^pUYLv<C`wT$WmDeYYo(PF~%^K=+nE3c=>WQJ{|+qp9xHv3XUOE;{&LL8Eomt=!mCnQ*>!;G"
        b"{7tt#M-j-nyXn9geUm2>YpzUdgx2)qc0D7=?nX5uipkth7LyFcdur<j^~#`9POnq?6DzK%4r}ms<wXmf}VOkXazW3S?9Q@*ehSyFGKd7"
        b"iF3FBY5%+)i-s35H(AAtZKmUem!~Lsg*_`?2kKoV0iHxbi1GQQl-^ns{Ilxlg89E5)zR?B@j}X~O%*v#90~9|b6_pCI(9M(tl7h+NpXd"
        b"`T8ADema~m*;p+liGm(l?m5cZzbyZc|A}Z{TTAZVm5M^g52ZcSJjTxgv*X7o1JgrkGvf2WL;!<mJ`KZn<PpGKhV$a7KThI(ioyj-_B0E"
        b"xrSy2Egjw)0&Z8fuVBl-j>>OSJCa0hz5dvXVo;@e~vI7JexPi?BpPz;sEWSRq~!iYTyRxpz;v$tv={vZSWapusk?73gpz!QwvZLbP}_v"
        b"Cyck&JtFchq;|(ml?k_aQ3wRrno?<GKfEp2zqd2huN5nk?3DdyO<=9aY#BFNRLT=Qbx1WvL!H?bxRC7GIpBrCOXzkH78Br6Z^`st=#iE"
        b"%A1<FRQC=c!379O|zvYtkMRiy1=L!ON;vR$@1MqKJ^@qW&WU1S-@oqqPPK4Ga@sa=f0#x<u|y-fFWD9kg*^rRWDl&MZph7x1%1PDT*SL"
        b"gC1zTuc`Xqch=pZYf~c4Wn{@lcFaN~%?D&*P_S%cRs+{{Ss4UXIwO5kQZEpJiiXCB4XbFLLI+-+xmmh8WqK24YRF6`=)8FEn8##@mCcl"
        b"#JUc9Z^M6V4+|H&kQ;sRa#wLuI9mci735k1#Az1X38GFTH$?tmm&g=6VU@{`W0q4Mxq)9e<O|a3s2mE?3adB7~BNpb=ICWXfDzB7f<#j"
        b"t7vvo|x#mT&LpqnbaJP409_}yWx$UllAKiykpY`=Fb<Vb{>wE0D=e|dKjC;Vnn{s(n+^tI~V6b|5w0{WBP1VjjBWrqxXl+$de5vJR-d>"
        b"Gbx7~>mf3{#;;<u_aW9aO8R(bFTH3;&{B%?}o59MP|#=U(I+XepY{H=%m9C=CQ;!bUn~QljYF)o9uYNF!XtDHSRvhtCM8<faOqg_8HB7"
        b"!Y;Ro=g*O;t|!|ka|YsPsv-7*u-SY8S!d1o@ZJW^_!4u#IE=2SG&<HRI!GNUZphQ^`WBa{Pk5^v(~#(r-x96)A#DVBaZu4y?4mcjajlz"
        b"#R(8|>3ay@Ys%HRTtOvShrTiwnL2*%bi1-eH}eMWf464cy@O<&DaNu!+kDGdQy)iOmqdjfh~J8UbMNd(n&}p}QSld@N?A9W`=sGFKZQx"
        b";`ozAz-vrJm4dXlgdmddUbFfb(T|l)>xkHv3pyp<S?Uir~+bTsWFQ0AE4Ws6eB!(hq$->drStwvJq>wY-RTiJK3}pxcO~JI!AtKJnx8z"
        b"xsN*j(Nzr#{@=6Ohu-&%obIjR9}+onKl6Mz)k9Df6rh?<^BVHaBs?C<nJSYq4Ye_Ie@ALlhhmMEB1Uuq&|W@vMAWUMeUqhn+=oqv5gY@"
        b"TYW7p9wtqUv*4wtPQk;vv#$N;GtF!x*^rHL!i^YiPT-7)2t$+ov99dRjqyRjz`t*^ov^Rk>V~D-}7^<E~GKTJ(DulkxJjNurE2L)1m-B"
        b"O(G)HP1>@n7xO{ch7himt$HoHQaSfaM5>Kh~i;swY+PUp7pZDXlb~TkS^!Cv?VNtC`e@B_|l@5Fi@lrhV}KyC>@f(!amxib%`%dT8hF`"
        b"4#ErJzMF^xwm-kmT=6R<Kje0*Qjuu3VAbde1qS2+9IA0yXR$i^9hy7lg#9-Z>d@`ww_#`AOyV_RxmReB@3}D5;2A>BU4Yz9+l*zwTGJs"
        b"+j}a}kL@v6x&;JI<#PP3Dj#b52L0;&_N2G^A12+8jX62etR}1od$+CpKW9Pw_-O){1Q4QRL<9|esjign=WesqIjV`!Bn>TDyK_*>yCcR"
        b"TiRYDwy3f)DMyK(|H4e%A2YkZ&tPwCMB2F9_EDm=K1QePpdVD7#{yw3vYN9$OYE;I?`w)3dTypgTT3&5@MBzB71SPSBYWj|3qMIJIIh6"
        b"bluD?ZH#R>Y^tG1S$!f*o;fA+Vz%V$(K5(hVMb{G8OpRn`Ww*Nf?rEpNINjAFSEX?ZR9m?-5Pzr3oQaL^o7(hx=~5Q4h6GH4_%H}#QF6"
        b"y_`Fp93k<V7-fDtkeyDvg5fF3pDAGB#1EgZqA<9-CW{PQv73@uTvwi9@NBcnt6zWA<F_YN#sv-0b4!pek!hOREQJ3tnhG`ogPZ%By@mo"
        b"Dh_NA*&yp?imqH3s*q8Ui7OODw6bV5F`fS0oh5=ucm@irNN3QD<qTvHC1kZ3vKw4JE^Cl>T%8iknJ{Ky+60cp<ay96OxqM?v93|Oc)5Q"
        b"~dXaK?>O%e>)MR@9f=QP#U0lL2`N_o!Qak4CVJkm*C(Su{#P%JfHZ+{+5ZFR|m46Q{uI2b$*J4KTOGx~wy}z>W!m2eUg;oAIZ3$vSF*u"
        b"`U>>YZO9o&NV&sacU+7iTMv<-KT0Yzntp-2(8!vInw7-9r4^Hy{D!4!kv(iX$31**(}V_w(C6wQ!L*Bg8<DW1Jl1{p75RD200885*m<0"
        b"TnoC`j~LWc3@*ntx?>YM8z^>lIT?R^uAevV?o(wrv=B!j{DgIAk}W`ZHM~V0V14V%vAAWpsJGlaxl7Bc*JV7}t{GAaX;;*;1M5lsM4v-"
        b"Ym<jrnCFRg{!GKEZ1%I)-fx+v!+-;X#o|5>Z7@(P$h?VAE<M2dG>|nlz5^uk9SlHAgKeRx;t)Tv6TS>Wq^n9ooFS7Y`)MuN;Y3o3vIxU"
        b"Vg6L~80=Q%nF##@DmU%i;7m?6as$jYGTfkHtGI6{+9ooIeD*O~G;lXAzdWm6yIjmXs#~xQM6<k+t|k48V%LM!+VG#@e=<m6{7(cZO#hA"
        b"mh50#xW1eRN$NYN|aLj+k{~5MbB7Cf*0Vd?U^&7Pj*WgNqn8=`zpe(vP%|p(Q2OkW{mgDku>7jlumJ(>8MysE`aY=VE!>yl5*FPS?w&o"
        b"w-|6(xP^1$k?>Xl%1W+=NK9u9lk(zkRU;n!Gi+85=q^VTpqB+y%Q#>ZVTcf{BYV<#*fke$zxGo_=sS|vJDP^(NSAXlr@PF9j8%PHTK&y"
        b"s3H!^9d9_?VG#KAVn{Wh(s6&e=g%YkTxARQnfM81A1e<rHuu%2x(qfR7OXa3Fz!w!DvYF30a#w-j|wi1Zbt9>}?4^0HvwUs71Fuakdio"
        b"AD-#$GW(aP~ndu=c(wwWYvbqTxqL75JG19s`VW3kfHz^HK~fUFLN2g)}*sGGz=v!C@d>SBq{bgt?<hD_?3iAnE>Q!%PN8`&t0rV>Q;U7"
        b">1cH*DOZIyKp9%UGHDyNWmFbc8yHg3itBS^tKsY9*|K!Ozx(?pC?mJ(bnBlC&#QFw7Ttw@A8o+;<5-8aD!CvIYJ_j5s+4_m&qn8<CPSp"
        b"Gh$@4TRhSgt@05aA)o-aSI;hoHuHj~qF-sN2tJ~?tJqs_US%*Z7S8}!QoGQ|b#1CEWXE=UDN_4S|GF4?1oQ-~i;{%bS#~-r-*K!7?c=1"
        b"Rr$<*uDN=ZRP69s}=Eh$X4=0u*=lRl)Fblo2}`=5<_*Uq9fO*Gyy#INC=2(NeTkXr7^a!c%<5P_$d+Tgd!l$>Jma0d=GJ&N>FL~-}Qsi"
        b"sQcX>{B&bXAl46uq#ra<I2(@-M0fqput_B|10T2oBm1S*XyV&2yW%3+k(GkXu90DDdnhmxg4Ch$Ef;FxpJc;rx(bO9j5p2(@KJBP82LP"
        b"Ot@QCe+)EHCwhC9=OHI(Xamtv1W2zx3$2A(D~k=87I{CFh8Ij8w&+lRFU!E`sG!?8CyRBF6+0f`|e%JH7vLkYOVuav}fJ|1{`4CGh9dc"
        b"4#;<~UedonNsuEPjP)d8frH0-Ea75mb`EYe@t8A&)wZ-rQyA|ss;7=FjJE->TYK~*cUy_Q_qH%@6CkQ<%0i;MC&NGCFCtB#qY_8SjYIx"
        b"faonF(>QQ#HRs6#Qh`sb4A5P?IlLwd7Yqy53&||_ovq~c?v&w$E;o?O=E<kQfw$NF2F#ZC9-+dN-&+EMWq$@DO!CxHf>yI>6yg!}5$IQ"
        b"M)n|l=xQ<3#7OHkcvAZ*<N0R-`96a9MAzSv5VQ?fHQrlO>(fS!RYsO*<@&;|~zajcEwZ1+if4hc(2P%bN*_#R2O&7}(@O|1aEbk~^RDw"
        b"sMMn~22nMB6CUwDL~)G%~8Y=SV;1WebjFPjwX7rKpocYB1kYOJK+O=}0xVZEb!n>eFB>IX(LeR!S-|Gw2aJnR9{+J?3Wu8!!_u7kbrbw"
        b"`9|#Jje{1{3Vz-Z*5`hEA1G-N-Q!%5{hzOThD#qy3}@i9LgtNHSQNYH?MAq_8Md;#0V%*K2|oPu9@sn&Bps6x5F+J^YzjfH!355emPk|"
        b"{)Ll>+7-R{l(B(C?hB@piRZ4xe~#aR8H*$>`P@d&0#Q2>+!%@-;$gs22v52=rde~EPIaSwjU>RJAk$}OA1In=0fYKRM=3D42O6w*`PRT"
        b";VO=udN2*OOBa@11Or=EHO@nr$o$-GnKSbsbV=mJ3K_4Lo9g|^8O!;B!mM2oO-Y%<;PVui;eey3^k^XCtb{_orCl9Wwe&LZnR}cNUWw="
        b"vdgU@(gX7ViCFQ;-Rk8;Mh%jw+be+h^38K0MNrXi#98QTvKAbW20vG7#R8Z%@|VHTjdKx1+(yab5d;P3XJ)-`Ir=w*vgDZM*mun|GT=^"
        b"`3<&r*EatFowaEWO$Vbo^E9syKy>DQB8QNn}MC$yVTEZG78tHdzv1Uk0!w)|bh@ZA_5HehMp0dJ$udt0(}hN~O#HbA|s9ro}k^p#2w0i"
        b"bX9ETLA~Oi<&4{DkPg|S6tHPXmoaq>A9oBJ9KHThrK0--|OalrOQjrO_>Ygd`j7I4^)&ZD8TWeDhMCI3C>Hrd+NW(G^-@>^v60;5S<R<"
        b"Nr_kZ!&?o2q!VtaRKf9~oY@?qnz&S{Q<cSxD1)c`CB7$K7!zH;nPWX|?r|cj^AnAlE6a$9v>OR>{*BueaQ3=_dR7{Vyu#0j?|7B_eF5{"
        b"}ti`lFo+EAgWNEex73u;ljQ_BfAMSDO-#3^~3jYPd2dvEVkSsO(aCM&=BNmgc9?;GW2Q42xeaHeO!3Qj%XqMqhD4IH05e^3de7AVAVjx"
        b"m|C?$^D2(ZQWj=4(W1(BdNVmqe4=R6Z2z9pF+<xaiyi_KbAE3lK(N|Vz$9h-}R_Hfmet|oNt{2!Q+JTw~#$=5-QM0%>@_>8);7Lg<FRl"
        b"K2}Nwbl*Lrqf4BH~n^iZrxQ1s=*ci~UfPL$C4c680nscP8_PU>QTwRnfFVRz{<sMOfSF{bjW+t04VzJ?>0CxL!BmyKAvOgt=tP!VDL75"
        b"-OPm;?gqU7ixl_m@2%Sp~ft?{J8%Orcqr<J??*)cZ4IJ)Zl?ma)@aK?7DoV@~m~`_IIV_-V~O@)BM=cK6NaWxz=7{wbN9+ofXfXKH1v6"
        b"x0Z2CD1Nq%Ba3DF2}^?G(OkMj-cExN5%Oj519Bh}<S;jc*#6K4t)OI>*ru?n<^B)v&zXE$fSyiYZ)QwBe;n|LA_u^DM0f!!&XA${$rPH"
        b"4|E#fvmiuHh&P3X3Q)r64Mc`vw;F;LNF*u`0^;%NY{AOhmgzzJ=Xy(4=(Kx9QCM7{-m%&L!bL8dN=y6*?ar99V+&%$)j9_IsOU|22MQ~"
        b"6fh1Mj+Glh24CFG#Lrqb4%no_UnNj*}NvTJ1UlR$ZmwgCc*5JEr40@-A(W|-5ImcUlgHe890?&BQsN2<s|3mC4j!7Jv7FIrnyDvW~++{"
        b"kFfk?P}uo9H8Nj#n~Ty?vZdA4NXL5zsI_airAwW0pw0+d3p=rkA}W+3a(Wy(?|H2wBchTLSuA+jw)2wm2zV%w{Y+%tlew_*?NE%imKo8"
        b"aGpEg^8Eh0(Q^sSS%_W%}fE2tvCqq8=o}K=AHhT=l<ri0MO+3pZI(B4=76zl)0N+SYV9Z6|}1}o_@yCqdZ-<PBc`dXE<B*4ZHjVJD3v6"
        b"-#HO!Fc6i#CT)w_ixxCs3weR;cTf?48kOqI$H^zRl1&v_CdIc(3vcSRc6E3Am2KUT5j%vUy4d?znN;%RArhTJ85P;@lx3Ii%v$Gqyc+M"
        b"PNzl@ETS|K<c$c_+iUsaaUs&rPa{nh&+1HhS6zZ8HZ&${V$4;=4EQ;rc{c?RUjI~B$j4?WL87yXh+-bkiHmJv$U23IZDHG(%>C{xSy{O"
        b"HaGcTd%;aM-=b|sIqd|Hm<a>;V)WZ1UKx9&`)&hNw0u>8WDTc;?{D4EcZPedk^G{XT4BdLR)PRh7TIp?L_Vz6XsBT*3TY#1}K^660!G7"
        b"l2}%oQC(BAjA)W1sFG@0`xsS78?9?ruG$M<p3IZG(Uri8~PeMB)%~s@MyA<PzsFzOl&WQA`txVg3K4`e>|<=E`WPin1a)uHI#RTaxWkh"
        b"d6h(cy-Qiv5MU_lMX)RO*owuxbbQq|ALCAq^4{&-uT_u_n$2YuhRE?(Q%fnV}A2l;!V@DlzXRe^Jr9r*5!TjaYtLEhuy5$K&+R@+@g_V"
        b"O->%FoSNpaA0;EJWF~h-BA`;sCAlD-({Rws2K%STZ4I&SgE*Q$*qP5#7zBqvXib9M{K>&A1HX6Gr_o^;i9F5>lWmDlM?$RaGgpQs7L6-"
        b"IYx9+%$D&b|&|^`#=%aPOZ;fE?6&vd7BNzsK5s_p8UaYWKAV?Hb3HegQ;z6IG_qZJrYUMVTK=ACgBY~fxAf1pRi&NdiKCZADR18L|`iu"
        b"l6kyS0}v-4H8`ik$XsyelmvSjTZ`_J|AWXoY1ol5T}uv`_K*rMuA?bfDzq<}^5X{)j%HWjJ{l(j-1s)pmJW|RYM@Y$v`wk~IO(joeF5s"
        b"u&mW}KHIys_-#@-g8J{O0--LK~Nh;#F6+1JP!nwjlVl?SN<X?bD3-T2ea~D?z-5(0@c;c@H}OT}!h;txKX_A5NdG$(b{5+gXlRw^N_a$"
        b"+wZ6ZSA<)(pUg)ZMXxM`c0(-&!B(xQy!RmP05>QY8s;L3F29RZDxNLEd(f);>atj0b<C_YJiyWSlJWwWDFsT0;*xhm%ZL<pIdRqjmcCd"
        b"yugK+R3RA`hhJ-M|Hm@nl;Umrwuogm(N0CV`3<d8_-Q#_vw<%&9BkU<m<>;!C8<AZ_GHgJzTsnf$H&!MK3Y{@t%b(9evi=--eg&B$OZ4"
        b"M3@_kff?O{bvsReeQUC-wyT5NN+0~X7EII9t-(L?szrfUac{n`D<D*FT{$0*+Evl0e?_wzpN+q>{+R;DTO1f{^!V^8MSz38iurWbL1U&"
        b"0#FQRY!b>o&7qk?iGMq)y#m9GH2YvmWVd{=X@<>Ca!F)L$rw#nh2>(v-XpYuge3eZ!f06l(bm9FDiUp^w~1pQ~IOk{DVDCczDZLVgo5^"
        b"?6DA#Rx$NS|$^OO3=%u`bPHDe3ElXJoAS<p|{NiAYKGaOj`6k^1gJCKR?|u#Ez+E@~m#ggugN^uTzgxNm*Zc1DgtwuroIZhOO?^rA47$"
        b"|}dLM3He!h5Rw8qN1!$2>~c%ZxraE;2OyjU@PJUuNTD$tqs&xwrkjW_v9Ik;CGhY(YPV8gEiYCu{F5iVP$THW=)+`Mft=!;D)CMJc7U%"
        b"_~&}t8NHKKuPp2-tOHgDlwCmCDU9GZTRs2{0^J)^vlR43p~dvr_7oTgx{nQbwghY4Osl8qk>~N81nor{W`(fbrN;CC?%OzYRQL#{ovFZ"
        b"DSw!>>?YiwZH>F+@ep}3mHPu@x^0(6?oAy=#oWR@!(ExFPjiee67`N^L3*u>s99pw(Q%KA0qCzlOQWaX{7^sw7Zn5L5>Gzl_qb4*1#)L"
        b"0txB^F&cGUJ5P&OluUIe<g>vB!&a+x9PwOv<ZZx*t1K_mOA>aq-mi%d<Ef6ZAJ^?C>%M99>f=}{Xa9}+?}sSe{31PSp<Y1xijDJqQJRE"
        b"UVUg95ceHTrf@sC8C=?4tf-R)0)tkHbc{r(+nm7d8uPozR_<IR+suj&`ouIIUSw;Q8vgfn*->qWJBlmRJ~@Y=be;x?#(pL2|4nvrZ!z="
        b"G3NgEpme}rC|SDbYf1ymTE&QR~PRzuweY9NJ;p8lJSQ7mDEAHOH{yANbK!`$!hQH8l51<<S`0Zd~%P%64rVr-*)vHQ*YZY;;JxGFnMeg"
        b"TP%KA)-#vJj}-Q50fe}0keMK?7?&aaW)&1<=4rJM)Fx$Y4x(1r-f-sei}Le-Zck5E2uLd3lSz^4qXX<s6Pi@yE(uQ5)XR*%470M=qZU3"
        b"=*!x{PJ**v8$NHWlVQrI?3A8Q7%9C#wUO2RH_*08SP|M_Qoz}ioLsA?HdQ4mRClm&*ip0@VW(r+q+4J6X;3F8Zy>F6*de>B-JLi;}+k4"
        b"rvC*oASsVrtUZ>$JO9Q?&ne=Ip01|;*4qtajz%s|TrjGo+GGZ6+aXB$H_xx+rTzhrZGP!?{xokB(BzRUHr!JUpR_qF0x%PapQtm}qSmS"
        b"TJ@XU|;67YU61rZdR$gV-DSpj;hp#=7b`K#Y(>l9o>O<>V8tW_SBT@`7@3l}`T(O-oK;S)35Mm8u_*lq`Ah-8U;%;voBVxY=cE>PnX?I"
        b"QY&nw4@f*T}!Yce0@hwnuj_3mWCyMdi-V)OC03-CwtlLTSYA85QnEP7O}h)@kXe)(*Udij(}!g(Y~;@|LV=uODBvkGynP$>#v(iiS0Hl"
        b"OiQr>a|*sG>p>=qnH$6UNcazk>1DfH1dX#l$TW>=?rs0%1|-U9kTq2hO_K=P?Xj%rH4;x=V2VBCY+@NoI5CppN1)<uZ>BYW$T=QwMr0W"
        b"FlWLIp+tHz1E@yiEiOH)>UGJQ@RudJ@Rr4bHdc@pfU*{HUc3RD6)77YD<i9TyFP(G0w^=oUD=BPB=%fjo;@w7090TQkZ-@cX8XUgx+@("
        b"0Hdmd`|Gl9E5bB&T@<H>5lIizpb_I+QMy1nP(sG2YjZMJC+1yN}qTSG44lN3d9>c>?DPU`mVmlpM2nlMDPJ$`=JxxG;ofwbXXJ6=+;n2"
        b"K!G$WC(L5G9-FkZzXT+|b&&v03}P0a|#2_P>Ro+^6=ymlXlQHu73B!jN2E$k3TezqfSkK4zsH0p^m^<(Hfxx+dS@u8sMhXfh3|YZo;{5"
        b"LPkq60>?jp9MQ<lF3^R#Z;xbcQguv$x2%?DoRKvn_t$#VBMUBxa{X<DyRYmTl)5DVU8k2rcgn#9~|IXA+w?3pUfeepg&}Nm4G^8WE;~!"
        b"mWd@Ma&ds8Lh>7VmNF@sgkHdPqP^!lZ21)aST)$1Lh$mNy9{Jt!&{n^VlpL$9S81$Je>f9Vj*MA#f_P-ZZZRD-bL;zP;6PiP@237vL&%"
        b"iNc$U9Qx3^poWJ#UAFKe^Y|VoqT64Cg)r)e0A7J0L-$Pon{ePF-aVLG|q$Kmmreey3rp*?6Y9d9e4*@|v0CBrKL`__XO2}>{y#i353a|"
        b"9~GHz8+AW$G;?xh{Pv>@qv?3m-MBTzq!KYaszI%g0ddn;E0u6JrM_py|E-Dzx=N(WE;@?Cf2_D6-D>4k&E8zD4tEC+lkKyzyFj><Yy_c"
        b"aVe-Bgy-#P2SbdR1?$RF0m1#F99ae|5HGu$L`~$zAg@v1;0&tX%xGWSd}9j4*P--Xo%W(jywGTkb4ca39oiA|@>;G(ky<p_)-4gBI@mi"
        b"zYRYz*hx~lGdQaT6q>IIqS1{p=|8!a8%h?Zui4aLvCa?OXSU++oVJ0Z64#b+CuT%d-+vZo|HYgbpTs%)u&&r&wiH*j*JNG6oT>^rb|3?"
        b"6nQN3F!*NxOB4gCZDz5fpK-PfoM;Yjs3=~?MWLdI%sj&T)q?RYt*Yo$V1hYBtcd+(-)iyXaMb#i8wSknLtB8N9iS=G7uL4IIux9KwN_R"
        b"zgY5sd&KbhGT{S*XK~8D+ri)Mi1%vYFseMs$2oB*}6}18sf&=j3=pILLL#n;orcxp=B~{1|WZcBCam<8X%4y?@N1@Jy(j*cjuG?CtL|F"
        b"3Is*}svAr8!i%2vA_k<F!`+2ZK?pA?_N^5jRv=X5C)h6!ID)#NAZD*V(yE-Aw3@vE*01Z%X2ZD0A@t^00=n+BTAoR&y)@thHA0#P;HoL"
        b"q07lTae;x~!D1xlRQgBw|!ci#i1sM6Mmq#<Uh9p{Z+%xzy0abLiWmQKnNDp%6_xw=oPR&?QoA7XB7k4N!`5^amBZ7XBeb<fxZ9<W!PfW"
        b"?yo@%gY&*bekd3gobiw@S5HfHJ817=>)7ok4<!U)@!5?U|X)yWE1qMZN@GMbI3K~2@;)#RM~QDE=i+$Z5yR;mYyXf7Na3I8&@x1dJ}c6"
        b"mN}$_Voec`S;B77*A0E__++8MtlCppTqj9Cpv0O<0ZzVfzmG{k2K!QTDTWC=A;NNPc$QS|@kzlaVG!-x2tI(zH{b{E@-4sO7^6T3gN8}"
        b"1)8x#bO&L&~FI1NpL?sD?j%E$!NC3f;0ca)Pse}!SH+E4rtTw6JH*LZD1n~1R-<VpZ&N@`@!+xk_v7CN1EFQCAv6f=Fup*L3w%&Nj6|4"
        b"GX9&$akj`I(Vl$xHd6{@?2IZOZ(IR4?!mpO4QwOMdVeJ&@3mJ+F{{D0B}qH%zUv8#<hAD2C{mlldZ*<=8B;#f(fK^WZ>lyY=8TdL4-Ge"
        b"HbJPSKN~io(RZ9OtGLi{&=A%BV%FvN%B#0p6=KAgV-NsD_-LR7ohfE+V%il_4K;hN5oPPYU|3_09gAtT|wpawY8fmHhX(%`l-&WaDg6d"
        b"&Tq6<qY?9HrK=`@{MmU?~wFfiFS`kY8?By7Fq6PNa27IAVPEVTnTe8EqxK@mfv6%)?mHYl!y&`SLF=Ap8|L=!bh>0)v<#jSB^o|l!L;j"
        b"W3A=Io#=4W$1)|9*_`ua^hxz+7`4=P+Nof2Kf6jiw(qODO}DDsL{)mKKBdToOOle#9k<bbWu<}-@TYS6|DZZQ?#Q`XK+BvPI))&F=*DV"
        b"DmphNs-z!cR6MynQXW-LL{n%Do^(!@d^hZ^?uXOUUpX(piwU=|aJ<zp(q+_3z?!Q9UUXE^W&RS3&h>l-L$K$8_N2;A~YR9j&;uGeZyJl"
        b"SR;aAaS9_bUyj*hC?KBeWr6ihGy(xC1`P>mFA2>Ep&TXT_+k;B;L^hbmtXR4}V@Hy%zpOhW@OxDD)d%s_DWF5MWh9X!ox@#4rM+|TIy;"
        b"9dwKge3gQLS}I5?H;ju5=haau|LG`@8wm{BJH}i#E}h@xh7q0sNo*aNL%|dlYUye^aE6y!qxEk1#xkwP>N<QV484*q!{7>oE0DSQ=c5i"
        b"F;V<F`+$ZFzM$?hY776U+EoffWG}Uqq_IaH#wVw*lo_0TD!FtL6%#sNWgS^33y$i35z4RzX!J*)=S|*saOc+ld?a}Ey$d5QvS_@71ww9"
        b")+3?!o5%aTqY3mb**oDOCODn~kEJcZkVnhZ($)!Eglw%$U;I^=HFZ1OTUHaY>0PU)cY+#;rgvGaq1gm`nM9FIOa&a}v}SKG4LYil$%g1"
        b"fa6gNQv8W1V4Wc<^jYU<c1ZK<DJ-I^5UxQxX`KS91(s4i5cj#`IOd-%xp~;>#O@`XCZ6UQP_8o0O%Bu7ownBP>x}f|l^jW#Hmr8ANLh>"
        b"&nD8~dA8X{OoLuR$BkSGS~&AQCfesfba<OGqm``0pFo#p3de!WIklgE9dX{E|bv!Ybs`^kIjM3CF*rpYlmOVK_;OfH{fm_x$*K5F80x#"
        b"IgszZ^Wi<x`a|UiNnNI1ZV*Z@3eyG@eAjY#ZUKgyr>UIB`7-p54vVhwoobN#-Q}#TV;YL#_|Z7LzSy*~a`CT5Xm@{tNlW9y3_^>^U*fN"
        b">XsL5lE#^JrCLa5-l8@ReeUbkTn^WiIaRPMPz=@oga#ZG=i06<eX~!Q_R06@O-KFi?;sle9``D)_)V)u7TJ1NT@}&Va?B1H7%&nLeeR`"
        b"w!RW(k+~(?5nxZQdahVE=s_Wq9)r#evgolQGsbNCRGiIaN8Iu0p(S6kBv8~@L&LpnUcjAPK4e#LJKxq5UYmf@U7j#i_zkzY22>IBLk~d"
        b"*R;g-!(9r+qc5&Lso9eh#if5&eJG`QitCp5>6Fz;M_Z($T<t4**a2;wGj@nCFf9J~M!>BFD>dW}S&%9}ewSc;78S$l%w>aCjY0F5S+wx"
        b"QS%-!kRq-7w7VoyrOFCK3%HUK1z>7|3|j;`u&K9vel)&vkh$YpO8y^2XgwIy*#ii1Sv)U15oi_3dIWnRs4q=Rzw;uPNqIvC--&?uVt81"
        b"C{pE@Zp5iKxSS=ihs!S4kcEiFL*ax(v&<SZCmy0cW$XWgJ2J7S*lMbVWBw*@{=s{Gt>HHc-m)v`@>{l5@HoRHLC{Y<{DUBcZPkj`v+h8"
        b"&&{ahB=jg<m^tONdb)QQ&<w}mg6*4ev{l%7lr<r8LSuF>*KmIjS0g94`ex#y|S9<_tRI979(`MIOFssaZZ;bGCwb!SZ9%q3|Z{^k~<|-"
        b"uIb{7tl3kw$n$VnCQ9|@G7GE`$2b>T5i3_ZK44Io;}*FGN-@Z9E?(MFAp@8&vPVa-o`K6a;WzEJ>b=*W?Y&S*{juIlt-z}H-n}*U-X^r"
        b"BdADi@VA<QE9!hEDJgtu)ZaZm>-P-U37$PB$&+0kr__7Fe{V?;d4uKLiZ~$JMnl0gnm!plpX|fP@XL8y`fi>}@CkQk=FoOxdm<QuEzBn"
        b"E1u~`haFj8c$w_r-^ihuVo=;v%7BiF(bLn0~wvWZ#`wS6{)xi^S3FGLLlr0JCK&2ZnwOU0h|Ecwo*FwiZR;FMG(PV}?+ew&~HdD?zK?X"
        b"x?DW8Kq|$vu?Mwa<8GzlmPtx*e``Ue(9GAGXN?EbfgiAYv^>0y84g@OS%6VGaG}x%Idgh1|-{r+My3?&0<-2Ey=KTjVN@r$1?8=3+3`%"
        b"0#CG=G0U&AfepsjPo1jl|B+XP15?J*DwWEEF8np&*&w83cAhrJIobYB9E)S?zsy^^Q{%cL&+Q>PH}0sw1C-BW(Z+*^POtg?+2Z2PZ~X~"
        b"$BFe=^4m62k4A<!t)=AL4%u4DiOUpGku8p2U^FHBIsK^7)J;`YKW8*`yKsrIucYh8wuspqw$7yP4Ye2`Uofe`)I<B`O@M!i4uT-w8hk5"
        b"iW6O7FmG=yP#Yn@oR6i}4kN@TRAr5RSkBgQ7eoPX-KGOFbM`nSC(*F@9YZNq-ui`eqR$eZyUh_HGe(2DSc-(JD_}{Kis*RWW-V5VY*TZ"
        b"X4@6*rhefY%w*5L2hldey?;!4)hs`%&T(TYbjo(@1s*~GzHwyOOX`y&t+-XBq9x)LZ>4D<%IMRH{2Jm%O@mgz>af3XsJu=;t~P8F(QtW"
        b"d&G?ejbm=BaS+Wwye3oy=1+iR~d$LpDPRl+d^ei7l)nlR3P_JKR0?eSWm!0tOf>F3P^e6<5>66<6Em6<5<|kJWZCk5%+w#K<p-b6$?WG"
        b"hiR-0B(+0eh;}00<_dN7k4rk=PH6k%^&q0dEq-uaE<c1q&1r7@;T#gVoR~*o#(|qn5FQB8i8Zl$Ldt|qQZBoaVR+y(>qi;6=l2R4ETv6"
        b"T}uRugv1Mu%z3SvIe}T$h#L1K0(a$k71*vkley759_};?Db0|RQbzF@=_B3e6ct>i3vkJOcZCn3NTZi6Rb#Fk|EXP+sjCjWwD{Xhc^_H"
        b"K&iuXQ4jlO|cX!&x*F$o@@%0iETqaCc08TwDx5gPOAbE}v$soLdm#qypWCkb+hWXt>QPrL~C<toxcDFdnKEPC6&3xIjDwpFZNeWI>)?>"
        b"<i8Y?aH(a32pIzKK)(RrYCP4sD~AeTcTy2%!!dTHBgtC*gQc{Mt6r3J$ij5xkB9S}`kk7hp_BsGz4Eu%QriXnoZBH&4#C8p8Vpw=AYOw"
        b"rm+GIHb8=Ql-aa&C+|>ZjSD<Wr9`J%2>uHtX7!r&RP@$r`#IH&!Fi4ml*K=`bZ5I7%`aCNs{>qe>+q75<E8FO+)@QT*<ix~;dXMZtuON"
        b"j8dC4$W(gutpZ@uBXkZb~S_0#xO>;B4yK1bYuCA%7?miXvl)CBt<a?@UuB;M~TtR5;i$9qzb4%3XXqEh(WF$=Wj0TO;8n;Ko*ONIVmPg"
        b"ofqujl46;8qT+x=mmTshl5|Z6PD&Jci%i2>Fts*5S?SHzQV#rSL=R8vZ2GskLi@0eyRP=8-+b9=T~q?QZNoq<MUyTXSdXkR%9+b|?8wX"
        b"h$87E{&tlo<HR<cJ1Tnp);u=U<Gm{*?6nd=bD#uX5(mgshNpU0~?PVHo=r4qXo{g$fQiwu*F}*c3T4WI=DwbiWLWQa-QO;W1g{0o~s%+"
        b"6Qc}K};Xtt2kye%uJ&FHRDQ*xCm#Y4zts;kuPb}%zHz(O#uC+HAW@#sF%lAg2Npqq_#VWO7;TyR$zD#qiO<f!86L?9v<_r@RvD<js;{6"
        b"{JQr;P%naJJnPeBBjW?-FM+-rr6RWPPY0E&29ko1MAiHY&}58!)IobC$Q{4-S7y*oyfhNdAO7qmn-y<@gDruaj?0fuEa>iRvV-BOg7cB"
        b"n0$8a$3f_+xZtF_QRND>{k-@E?}>OgeYn60Rdcwe^%gLu1Fm;yAUctwK*B$z<Ni4^XQCc^^$vAehSxW!>hao_h5bTbH*2xqPm@pBmIX?"
        b"1O1eb|IT3t(oj*BihYKCv?(ITq0hRgNh+?*180sA5SmDAfPIsrRbbx~h!6w5)ubuyoaAq_bGqHGAw*RE0CXoHHyjc9E;P*G%%BMfR^=@"
        b"y=zL|kVZn|ga9m&BIxa_p#1&b0(%LFkOsj@ESd_t`gi7!9_<Ku%kmrK)V{bQVh=6e#Ab%t|Wu%l2TN3}3!f=hC2F6llsVdw)A7A=^c27"
        b"@FdLS;}3Hw``cbf<Y8p~YvrKmS<%kaF+t{TC{Z#MKqE$7nmB(Jr%)e=FcdN7@??8*}Nrt>Z-%4y5)_O5Cf7o!0RJz@bGlp6av%MZk*DR"
        b"nGtVXBj_;;nG7gNg5JdhZbewXLw{?Z@=cNV^ReGeSzzR@MN*jVc+Bzx?Evd1QuY2zrB+ilSh$7L;7GGUUc=esVu?5Vc(Y)O;PVV}q9p>"
        b"{G2D`NcUe=D6stQg@o9vjg*omtXDi`n!9)Ig)I<QfMvU?~$8d4AQU+eXbtLFm7yB*Mq^Go?JGglD@{>Tps9rk0}tEG{1trl}&$>0>JJ`"
        b"rJ)&72d&qp@VzA}9%F!pm|9ylU7J9DOH9p0E>;$yXp*2!h@+PmhbN%ZAjU322p{S4kUpv=dH%AZxQMw!tygqh)TFIs6`4e{W9_`Zh6Fk"
        b"FZ>+>VG4Y-YYm#oyg*7R!YFTsnwwF(nmr)fM%44cH{+JT#d`qlFrrsu+1p=cTi%z4rKpA%oP)kV+6j+seY;<$>)@bb>@SWAs<z9ued71"
        b"zH1#p0YvYF4lZ*r*<3eX8!fpEpI?Zth0qX7MIuNcKm^rg@i^`dxDjU!8h_d4gu9Xo2CunhRs6kp2?e@<+8&}v2yV#Xx1{2>)znS{FKZy"
        b"k|&g2&Z#2f!4xX#t}1$qv(Hn(hXC8<Nuf#GP^kmhs2WgkPL%(Khji2P@@nuJHD5O^v(fVijCUJ>m?{GLQVj9jkIhBc#YOVbcBgxwRTIH"
        b"f3<~UXxn<WTz`8EW@`lgTl;{{-n4M13vYd24~W-iRG=q_eG%?VIanLni_a4#pV=Sgd2~Y-r*e!NOS@TlW`k>KFUqimW>wi?4F&J@~VQ-"
        b"MH6XMh%PrW6nWy%XZAfeyjt)ZYCfz|13$&3sjSbqxhC;~<DRykTqRZ(Vcn$XvDY^#h$=R)O+s2F5nS$ELU1+BiiRa_0F_^YKi%iG?vB)"
        b")8PpdvcE{1{pqL(_jq_;T5n3tS^Ua-*%iS1?J4Pl}@i&K^B9?=y@x9L3edQ_+3PWY8QqoZv3X%Gpv9^1T3;#*KF|7hUe@(Xxt6Eg4M5Q"
        b"{EF8K7<XO}WFvvh{L!Mo3FdGr?-6}*Vy$JlSnD`ihox4)TaeR%N|nT%+CXMl$s?i>7b>&Ci10xqM)zdELd8bBgE{MV6^AZ$120UV-<;s"
        b"iYGX{BWeM*^v4a($cq2wDz}7+By=5c(<n2tw~{I$5h*^+QM=1*y?=l058K8!*NJPU!s0S;4qxGBf1+ge~wwPTcy{c|-DITYy%lxM<=Ga"
        b"y4c+mH99qXNYHpaawU%mzwhX!zwbYW4{#d>95L~<jr`lL~r`r^W#|U%c8Rf5!sa{?tfQA_Fd7|gZPSR3P*ae{4c1A3~o~=Pt##|@p@#h"
        b"pVhBtHiw^7sAnfE9+srj65z&@*ef90&)9&#bTBg@aG;_z+*MfLHdI7~%2MM8i#~0Qo?a=oHh%ImimMI4vN)wf!K2xF1+)7wD*jI;G=lb"
        b"+T&*KzI`!PrfPuLl8C~&N^F5}`qpyjUMG6*n_%ST3oYivSdy-jL7;pmThWP=fcW%a2fkAWKUZB=uH=HF>`FmCF9>`{N1LUvM$nAMS$J#"
        b"+Fdx#EGRV`<AT@#e$y@)BhF{JD;o9?Zur-t>6^pO9QoOug9w@E+4CA#Om9nE&$tE@lfYK?H-#e3gK{qv*|y4Ga?>_lgaKbhCBY79DpQU"
        b"m$9%S1M8zp7gBQcizeWx!t-RtVgO+v-_w)e3M~=O3#T?4Ay$XccfHY8)g}`4-kfVk{KnE?5$ArcryMMh!A(XC&*7ff1dV8}U%rwe_{6O"
        b"T`X@FwQcck`!W-Q8q<+#V2<;%vlkK|F28t;Zn|DqM3(XT^@?&;j8PKKwA4DNBGY)Ww*3(3Jz(2adNk}ZxhkO?tfF{i@)7}Qd*CDIXtj!"
        b"4v%6^owJhq@;M44^U+8Ha(ATCfiw=5n9)@NnQj3tc`f8<D5{uhTKXNuyO+NZ{UDhhB1QgC19@4y7iHV!>1HWXmARnM#kQm$xHM3?Q6_4"
        b"+x|BU%*6LZW`fNsLP3GRYz&YAVwT4k-wV98>DzMuJI>I3t3;}|mLzslGsPC4Rw#SQA*c)GTEBtP&w+j#Cj+?a{1<T!-(`{Pr=JppLGvf"
        b"01-ap1_M9CJ;b~Sn<E?jBYRO2~t!Mmq-0y=h2r?ZMrkLaXw2TDiP$rY`Gc3tVNexIbvjs--GU#p5nXP=-ntH0qX*>qYt7JMt#1AXCi)@"
        b";d-1)5Y1fb4z&u|=1knNHG$wL45~k<&G`o1(*kMzxDi;v4vaa+e>|+Q1KYJD=dUrkL>vjIG_(0oZYJ*F8B|<DF_6{MG40avHm*Gm+ZJ7"
        b"~0#R<$A@T`a5Iq6W=j9>HdqKxg+jM6^*E&BB@~Rhnwun>FIDtt_(7hc528Kp7(1)<u6B9zqMFdJ|1Ijb<}g`=Z9l#HLivc_w_OMykA2W"
        b"nwF8V;QNU2zz9o1Vb_wlA@9HbEtHPCbm%Sb*8Z;;Z{J43y=N?4F6QA_YFz(3mY&ZWhgLOV3Dy4KA}V_xfjAe!C-X!yo9~z->f}4e?Xea"
        b"ZrQ_RasOnov!*omVW$O_3@O3zAmQB;8TF*hs+ZjCIphR5k#*IbPa_bK5KvrwOPf5<#EZ#aT+-ytilafnB383LA?Q24rQl3LKSZnjCTL0"
        b"X}<ha)25qWTXSygpL=P=?k2^>w#v+yJiwG7esv7LE9)jdizZy_{*gwio!k8yoPcX+7?4=;i8pjIh33>R25C<;D}_pY%g-fiGppwC)4ER"
        b"0m$+DNzuoH1w_r`#B>gmrS`^VO3V(6gMt<!?~q$0^4lsA0Db0UkSV3=459U4O6PA`2v@CgIFksBC!tV@E8HeAdGJ`LZs|PYJ0rkFn+%Y"
        b"{C@bT~Z-A^%2t|F$uD13!Q=|z@>l_Jo;BD9v{~@bT7VWGt!pfqul4<3K)=c#YfO-E5UCN^cMeJ2rM4B5-yi}Icy#%8)u%RvLua_xOPV|"
        b"4&<`Cljfo4F;>li(?@NL=`a|+Oci0=(NpxS8Vwsj8+6yu9C;WGe3ntww4|c>2GnkFn6^ns`H--6?IiB<tgdh@b(4O|5p$~vAg6gFIYi2"
        b"WNgM^@H|Ty)M^RCBC4ZAu%0s!kO0?j<SE!g@O}CFG+j^>v6Rl0NOAl3}s#2yhW@#D6v3{?tt=ge7w-TET&y_6S>(f8$>O9r3)G$h-VIg"
        b"xTN-fbtpcl7uQ(MH&ZIRG3Vs{}V%ZxR<H4I=Imy7DKJY;jn8HWOiAL4h<x@9R-t{LArh5a9(d@l#SYAJ*AqCp6BsQnliLKVk_aft6oIB"
        b"|qgUm`a9ds7jL;+JbQ5Yhw_mZh8n+JV*yWe~a+HI@$;ec*?uhe^tufDDt&%-W<@)RC4PZC96v`A90lx1N2xTy+%_laFo2(n>fnXSpx@k"
        b"ZYA<43M&mDW7<`>9~CF!(JfTvNc|~d>XdV?h$C(t$|9#+9}MaFEZ1VTLEe~h*$CRv<)y3keZ|Qo&fU-i5=S9bV~P6nwb_n0295J+h#?c"
        b"kk`N%(U`%+Tz<mk6wDMxnKZc;R<-^Dy`s1<$rjJJh%)tZT8J|sH47|DIZ-K&C%QKhbGKDfs^yk@b|uT>4A#$D*>=!xw=&l8Z@HnAyD?O"
        b"b(wt*3H0m>J2%*M_T;0nn=sgDILI_VLrNhw_G$cUN|215=K3O`U#L{<2+Lu^c#)z1?xkJvr!It76#?bh#GWIe785#U8680cw%ePH(54{"
        b"hNKg5K6hqOIU#}XDxOVNO8eaev<Zk}?Q)@>J59Rh>BYBs3MaXY#m1kD^tU194o;K(%=?T6(=cKUv`bF#skOGwf^N7Q!`1DXqLHA@3w$G"
        b"er}>)LeO?aAri5=Oc?Pc`b_f^Wu^Ejf|?ws4cf?=_1zs%@XK-YASCsL^De&Yzr3-R3nHhfk|L%K9m);!!KFA(&e~(UX$7CAM@q1Ys-t_"
        b"FgMrX(o<BFeOZIkeP`PX^_C(+}3?k9_`42ZBkw}ra7moIM%>RPx~S&OxJ_H$p0@E15(D21@GTVYF!Vio%GA~;iMq$Ny*r)4wglcI@TBk"
        b"9nRFCjc_I^_kEmf9OU>{kg{<qr*C9sF9$f4`6nxBev{snl-lA8JaD+@pk<$`*LdJ{M`bUz^^@8j>lU(bwS^wrOoTzV$MAR$-(pp8J!{I"
        b"J;z$LzZWd7-{X0s#c@7=ZQUa;lN=n-(Azs)sln@U%_;v+!%f85-V3bG06Wuu;*};oQC<2(_n76Fj*<?@#0irP<IH{S1{XNsvQa=^g#*4"
        b"!Fcq&?!&tfwY2NcMYU|e%%ubXq`PmNY(_+egfZ1pcmLt3lB$wJ!kYOBeV8v#5qsT`KEhX{r;_z}Or2vZji(O`-pZZ}!Tr%@yWJD$J;`?"
        b"1MSK=G9^IaZy(98Q31Tdj-_`b|q8v2t+A<;cOW#{S5FfN?4n?azY)u8w%F!2!6!S|quG34|*(dE^J6f$Pm;sBcXlUvDPW`iIiTH>)cmF"
        b"A>FHTKWnwc$?d-%{X`2g#gzd9GgexM0`@iJt{4At_1+?+fIj(UlpsDTk(!^^>TgxUwK!S<v5N5|K}9Gfm7anfu6E9QaSVA_rJvm5daBL"
        b"uBz<Lt>2qJYq55TKp+tDlY;ddh_MnLhFfM=Ob@?Y&wA4(c8T8(`A?{ujG*@U6CPzdn3`444CCIt)5l?cG_6W~^!elsWs*QqWhMrC2pn_"
        b"jxWrFbI3!&0quzW*PY*X@1I(0pGA@-W*~7%8`PO3khfFDn@rNuAZ8DfAk9{t(+aIiH@!*Mcn`XJizq_gFP|77hr`e5bm@6Gha+ut>^;Z"
        b"}o#@^c?Etr;Qmx<-{TF6|xRu)HDYEkQYt5Oia8g<&T!Xzz2ck7NUC5Gav{bv2Bzudk~gy^?>{Mh|9nrUWs!Mj+^E<(4N{;zbL*|fs#Ix"
        b"Uy+T-ZOEve$glRX<=(wJRLHToz<I*RFw^d8?L~868TeQ877G2Fu+<T|ZWeZQbzAN-DiGlHQ>SRD(PSP?P{qxKdR}L4+!59|QQF<+4PXi"
        b"-9}Sm(M@{9!T|8vC$|t0<5h`thb2u2C@I@x|f$CkRi^(RbQdSt%ESal<m(q<G=`mpZ$|upvKCrrcGcE3+r6hK9~)25Onzk%S#@YkNo-x"
        b"sRu`*+|S6=_6AEWA6))tNYVeR3ix^n4nJ3T3W`o%!Rc!?o7RIo(oD9qggBF@ANw3;T~lF#PY{gR7YUf+)xllfO=Pe_;XA;(F3``T5AKW"
        b"bPspjMU8%j9-1dPlWQOB2ACr+OnD3p&zZopEBFB<gXh$4+-D39^$Jlq9tO>;ZOTXCn??G;AurZwp|KZ`?*I`?oV7YV|8pCGJ2M|RkSe+"
        b"hqy}HJ@$Q3-*HzpJf-|+DbkaV8S<hby~K948HN7XE$!-wD6w#Wi#dZ9w66gP3Rv;U0_+Gfo7y0c}cEp8R58owTqK6E_tk%?lvoAI%V`6"
        b"_CwjV2Yf#j$r=TF+)wdrv15y3C=q)O0m<FGfnqIZ99PXUS~2>cLBRt=DSKVYHQ(fGgg&IGNB%)xn+x(4wf$I+6U%q<ef*bFk+w!xf%do"
        b"d-Tba-?P)?bU>eJsS`;nc9b(8k$~?<c>K-YR8-_v4aul8Wrw1uu6$%Uaz=m2uO#QI-3=GJ;wyPow4g{)T!|G20_1;kHsqu_#*B&0`_vZ"
        b"dmh61FGSZdo^E1oA6>6oRy7bSa9M%QZ4ggJ_p%i$AalugT+g6aRL!GV1Ru298a85*pjvb4!lYC-eNk_`eMsC{)%u}ndad{gDB+7G>$gB"
        b"QW0*@x?{d&Wi^=5Y8fR771Iicf@n(sR0vBrTuxFu;nL1BIDKwS*FHcjYSV5bA9mjCM`9W4wy;Q90LeU#~`Qr9YJVOB**@@vLY>b-l0-("
        b"#8NO77uN5Fmg8l^=k7W!KedPr5T(<biWo&_B@T~>rSGVB)Jo@OlPqMIt`0p;Y&xrBB!wphrjnzQuT8;3%`40hvtYKQ2$YD3clfwbIDm+"
        b">X&r_f)ae9n<`bxor3zR7JULIR3V3H#4$`tzR$)|vE^$VO0habT%l5Y5cXn4nAV+nz-DU;5D_#MAuW@%Xjzb9Yf<;_UScYX+i7N7@BYg"
        b"nu;A-odJoyB_SsLg8fOA}@>l;i_+YRG{^EU7iB2HG&iGqqs3YQM(OVxOjrWj9J%(E+}_>2`TqzR9+d3p}2*}s|1rF@=Cgin=u8g*Wio0"
        b"&bJZWrt{o7mox(FN^@Gs8NWv8fo;_qhdo-PTC40jwpGDo7nePc%;cP&M`j<?VZQF;aQItIo37zFPrqy8+_Bj>>1RB1w;$Tn*%gtE6p*-"
        b"tXWp>54D_ucZnAZc$GNyd*28iQXmCRgM^}Jl;^{8aLuD#8HH7LAlEA1)v=j{@C_}3H5L3Rx(Ta*AFdEw8cvN(bpiQyK*;_U*F1ac%shn"
        b"`-xa7uF2II8JwNj(TyGSH+nK4J5ejJQpH8!p<>wz1QASeb5Bjv7e7C}fV*iKC*tj55!egpe}ybN;`W|N&BEJgJCdMc(1IocfVFLdFHY%"
        b"QkfuHtdnF?qz6WnH`hS}UFw-T85AhAfn|5xs6g)35hQ?vep(LS6IbK06F5y<XUOSuffFV2SciF^>KN05Dk^vYo8++|6Pwax#giT&4>NN"
        b"2fg|Z}SQ+zkbQe92BK>ny36G*y#NyEFa?CCtp-RZ*zc-FsBchAJN}_=0&xso^4v3hL?$kq};-W@5K29bSl$hAhmHW(x$`ZndkIpT;|rP"
        b"_cJbX^x?J39G%JR(wgi>z0}p0w_aZAZmmJWRPAJ<SFc@SdiB;D#SD*{7Ik|{9+Z&#aMRRw?gO(+VhE~!cSqv}H*9KcB9?6}3<U7jEj|!"
        b"{|F|3a*Bidnz+k{sKd{Xf1CPi&UJd`PV>!Nbvh1!HLy?(Bx<!?Y>>PhVQ4w}gg#xJBDO)*M$tPz6&Sb9Q7a*qfrL4VYI;rcJ;KsftmP="
        b"7Qw<#AS^+;Ba2fNCWsIrLPKnZE|bcz5h)UHh=f5*cIgA7{Ro5hT#g&mI8kljEDtpRldJot{>M+yvqNwjP=NLYXCr9G%zw$BxiC#Z7z(0"
        b"jrfav!Y#jv>wx#Q{p7vug{4xj{o-;nzy23n$cdr^jtkx3!k0vGio50u1X;@oa3Ag<vr43f0vTR&AkWw<pbv1b);*ld~u-e_(XV`@*B;t"
        b"0Q=qSMccv4`B7W;cGF+Qul?iC#y;co;+@=#^OGakqMrQ#5%~9K=ya>kEklRUZA}Sj_!;2sC*GoGUj32o_;UNuPBx&T^DW7MI~^dDZA;V"
        b";AlONW)Zq7WcTMcf_2C9r-60H^VhsJ=dXEdWLFm}zefpeE;?15ija*aj;a#{8QO~81?B3ZZ_U-U8c#@yE*y>GbVnJdq8dUTW@iFTTh(W"
        b"$@+|9J)yc`f<jI((goz6GB)7a1&pDCbwUUXXHj#aTgtt2W>gZ)^KTGzKypZhGBh5=l8M99BRM<DuUIOTa+DPqVvH@5H7PmT%d)uioq{{"
        b";jX;YtAN3fm_qw?#uuT8ZW+dR1TcpZXB=YxQWei|R5keN&h@`17UWcH^__MCSIrV9He>pAc*$G3#x!xz+VhtI6wKCjri+AJ@|sqH%eZQ"
        b"XdA&_Lgr5d}WF?$enj`;^LW>R$}yw-vnD)|Rw}brK1_L&Rm+*yNuY%2$N&evLqVjG9n)cJZxFBf52DxOLtV5r7Bd+S1l5ABJ__!j2}JL"
        b"c6QdjxY_u9y$Et!x8ANfDVF_21N)833f-Ap;BHYrUg@cdNp8!x;SPM+rJJAcc}<qV=_GU5i5^2!;=cOE9ca=K+5>5>OC}LWlK9PTXm0W"
        b"Ms6RZf%+XO+U73F8=n6Ou{k4*(t5NfQu^AXTUyE^c*tR|D|L=ObPmYAkGt+Cy*5v}Yb5F?hT;2Zy3@%v5(EV-C;&DwmqMU#zkE!tlC|D"
        b"=-yF5(vA({w?+yJ2Q{5X+qtJgkDecpp35riNkHIcnq%Q-Rhdiabp-6SZH+<dXS;ay&vXNYP*J6hgP2>V4|9}-^w!^yQs2fyx@=p>SPSy"
        b"BRvmcfW&M#In*qE0#W~H*SNkx%Ir45F1uO9mfL9Takopx~rXgCk8MvS^{!MY@-E%WNNeF#v+Vd&f`^t*oOeCU-R#;&0jgPYV-<_(Swz1"
        b"a#(q(s*dof|!VZp%P-wg)B_r9DBkZ_3*NZ5;Ydxf|yyzZ7>n8}1gReCDD=ZDvrecu$uKuD7Hr*RIA$ftF4^WUQO$r8}!1c6HxYtz^>hX"
        b"y=9l<D-K2=}GthGeMMj%OSS$wZub)<JF#6n=`$F0I$>Y;_2}^4@R`!++|!WZ=uXH=P{m|v-_U~F-fobla?BYq?Ql()HKyheQc_c@unJ0"
        b"iQG+W!$z}w>1&5D8+nkud4k}LKVQmYEItFwWP;Pc9FnII9#Qrvqju+QszlNY(bb4FaM4?N{>~02Ie^P|bue`h72IUwZ_B{>_uD@p=Uxx"
        b"v{*5{J<wbSjzE_j#HI@y`vZa1H)v~2Ead}m)FMf-Ki*kq5+uDCJWgfWcjme9BF0s5^6s5_R-AR@-s*Qof5AJq{Y-#eOc|kZUNnQ*k)84"
        b"D{b{A9B@y#&3FB+yn)7H_@UDy6nG~M_I!A<I4xp{tq{+NX^{_kXr@gLbU#@D#9VT`Zwu)E#EfBX#}|63G|Osog_*Sq)e>pdX*idl*lNo"
        b"&|>EZQ18@}KL@6NQL;mgdEX3a?hH&W=~>M2R?eeK+N4vvpp9eqT(!^@+NGQv!0bL_bp-;4kbN?HuY`R~wh1vo+}YlqrfLMIDsxTIZb<C"
        b"5oazQ7cd6#fhRckryVSG=hepms_DAk))Gsu3}8lEM;AGHGsf_7>VpLw0cdcI@^0ZB!{nUuF!>`^Y$uE>UKeAc_})`$#b`=L1$eE=!2+D"
        b"it`^qQ}+u9E3+qifb8TDVp5?7PlYO2IB+ge5h&L~GPJ&!*yAg+p77PAgi6dRPiDR0`s8u`xcFNR>_LU(@w};OTEQX2DK6j;+~v(`GD&q"
        b"*pf<h{j+2@VyVMDh5&i&###^@jUY6v=Rc78^4Is^bH6_m~StunZ2Xa?tY2g%rEl^&JM+m|nvoQ%sEA;M6eX0Nm@=&i7k#-)E*ekN5<YO"
        b"L)nOir8^4<$}az^BM&bd}}gY}>bxq!@tC%y9OKMj1ABo&?!8}@h&<lk1VM6%&sev%gv)@>f@HrvEy39wiW=d|Q_4RdxJz#svPyq2F1av"
        b"HClDK-baxv`P%A9K9&LdK3tazmyrLvccM_yI`W$WS2u7Sx<Y43WPi{*oiQC<vOPxFM^Jg=K!dMwYocg*C2Yvf|w+FJ5hdqB})tbxZJ$+"
        b"N!D1UiJE_g!!+<$w{=TRJG8_gh6mfxg;tv<l3<yG32@cXr=+_5=sn_eQ6RyY&+hY#87v8sr|m+n)gE6N@W>ccF736=Bnkn3Hd8>)@_E%"
        b"%^v?&#`(Jpv&|=OFX)H;%zX0p@+_TW%J!}ta?E@06wF;+zb$jT9X07GjPn!#(;V36>$n2N7nE^iY48=pdaS!i%&`8}x9(<kv4ypaxMlC"
        b"{TQs3yGH^2+S>HP{n$}qltEZ}M#=d0v)3w&l9JiaA5=@HI5M`-NNk!BrOol)+UMeL}JV-WvH%6pakaS9{&q}prPD70#mGyTdiQB0RlvQ"
        b"L7WLIHFvn9!i$_ecipDDACr-Z(ott3ctCIlU&qFPg<+sR6iIY(+eig%1VAf#^E4Jt%F<)|#VQ|WRmaH#qk${V|db!kg9!FI`L5xAW=q("
        b"VQ!3kE$njpwP~oBMpI2G4xrGFx91QkAEePv-vsShHlF"
    )
).decode("ascii")

RANKINGS = decompress(
    b85decode(
        b"c-m~cWqYFCwyir~DUZ8*0udkr#DEAyfw*FE#ezhz2S|Y6mf#j6#9gYA@>k}Xw)R<T@BM!cHP>~%onLT|*2n0rw=sAC=7v`1hi4bolq(}"
        b"MZ35MzV$iZY+CIHmCmgWS%^S6z8h&dBsb0M`)h{Y3^;Wl-%G~P=<UX$xMc&pFLws3%IC1u*%Xom;lQVO`$7np)2K8rZDZvD6uA~?4Ox!"
        b"h0oPdsGtc)Z~;2dTr9CG4yd8gE>X2;G?&HQF84$;?w>@S(9E^Qr{EFRC!;w+Wbum^Ld+PDdc5&$C2t(_jq<R!7%BV?L*ZDbx)oIF#<*A"
        b"2@vqB@u_!M*SFTlr1ulx^6nxaHaC^?JB%Of+Huz3xnZ@w1)r)?@v}yBS;MD-!<n>tE8|?8T%4ea-#Y3EaRW2hlRc9YiikOMq5h^|WlLw"
        b"3w~aX7g*Z<ZUx$68&(_wvCmbSzoS&BpTXhbHyX}%%ooL#un7L;)|%u8)vE=a~<)K$xYx<zbGTB2bS+KDeCv&R%goC%l*}Nos7U{WAv-}"
        b"IM9KR^twB}%Dqc_0rX8Y_fKM{a06__bj#8pQc^P0%BdCuVZ27o&92FsZIhM_YjZ?ao-Cnu3o_TfnW)Ph$=ptI3*}J0rA{A_=b7)Yg~6)"
        b"cQSi7oswrdL0Ly3XxR&eff|Qr$cMH3na9{MRxE>{lG`9D;kr_xoaIU@hIap=-sR!uoo9v(BVmZ^i0i3K_%Ab)hwG7tikvd?aY<azO*3e"
        b"qZ9xoY!*zDSk>=lVIC#z?!uFU}*8)g-6`*Qsng=sZ0!P(s`uAhe`Wwr<MXd_<mmU*A4Om-cp*CG)+5#>#&`22+~QB+4TC4=hO8?}N$(T"
        b"t-__^ZGC1?V4`9-QIhc+0axE$i~?l{xN4>#(uLAe&lMl+BykIJJF~Bc%?f9#W!QlbU-MvUBQO?Gss8=;)F?u%pXW6<Y*upeJ#$xgH5i="
        b"-5pf&&wqFZS0_R({l*cCJXlv<*24edVaSgqB9g9HJ0KdA7pGFvreKxn!f-8gEK?3%Psu5mEqQnn)TIr1+Q(S)>LhjPnWGJOBc-Tb^Y9_"
        b"l2M4$Wl&`cWR{$)zQy_uoO=>V;uJe}a(DHc)<j_f(u3`lqUhlobnZ>$k--7`;nJ2m*&EV{5Rv;4<<02$d`1rtg+Izj8TV6yHqc2l`!rk"
        b"tGM+-{TtpG6bhN0v3&Rl8gcaI`0!_D|Qo@9d=?c~P4trx2klItk(y!UZooOkX@TOhRp45=n8^d;`@2pO2??=ay5a8ryqv|9>=7yg3bu1"
        b"k$#J$Nq4ot3`y)NFWN4|~9#CqaQN!LL+<VM;5?ws@M(N&KBC;U%%fWp92nFJP*CPK5j#A6t3#ZtGVL8BY5EO*#}!o~tlk6v9h;ViQ4N)"
        b"4$^`Fn6~Z<-6VIk~f+o^rBnM99d^?ieual+Norh|SCB6dq5h&H~YKD3b?Sd@aWYlQT(gwxEmroBs3ow;h73+@tAR<?DC;`lyFrfzd_!2"
        b"uUPnEJ&C-p_V+~3FuiGr$a!&8|I`gjGe9C-y2>dP#cVHwCrGL*0#H}c~*5=NnCC0sGxaFLAd;UaHo9xWTu@{sJgu=C~E5R!VVED=8G{@"
        b"{(9i<cmTB3c0HZOg(_3u*FWZke9f20^lr=jGB^bSFvt`M6JUw;RDzUk(9v8XqRi-QSaNIWU1JB0!bOZp?%8*cIKiq)O?T7ydBuX+3m+A"
        b"%AMTymxfg}y_=2Klbq~Tfac2q5k8E6?f_C#eZ`W)vbQ<qI6^ram_aALqufUTZ<`fUZCn+5_I~jSX)%Va?{`S)kyqM0E=%_3}v`ElP4Q#"
        b"DbNTLy43k^ousN11g+82b^foa6gn>-_Odw3Ol>P}9@S@&Ag`FJ@T?KK|`ug`T9?%FO2PB*zlFjRi?ZO<y=&NmUVKrcZXJMBZMC)=}W_w"
        b"{)<Dqac}f=usyf8<{Qf4H&&6e@#2V-m#}R+nU~K_{xz0_^Ta{diS{(@`kZG#Qq9-~|(|@*?~Go>A7Ek4WRVds9Jb;pD+CIUSZ_Ga)_lQ"
        b"|uWX%nkP8V`K6J8Jkll=Opw_oYx#(T?{>3$1P?i-)!Gr@cKL7yp3PWy_>#1R-xXF23|)2R0562>>6W9Fx~8iaiCH!?rB_->ME)x421=*"
        b"Ca0{t7p~<PCyU(qj?`vEn*6}D-^T@cV44)sRC;hPCJ$-Gg6->G##!unKQH4DEsTavtCQm{POFP|-&lOO%#Bd)?b|!sKs^8Qb=1ted&te"
        b"nX41~DFLFM-2g3U<F-X~Zs!=9(FVS2&lZPSi3X15Qu>)r}k>WLL57#k`iwze-^7uZt=iK27HCYH1mzs^rg?my}dGEy8o&e9gYd-SZudD"
        b"@V_=8$eI1d|rI_=B9#dhu<PZnJV);{nNk2ciSb1D?HsZ7J=&Gmmmj&w``R2GdbB`(Rvx&UK?oMSR{k2iWGn96lC*X`|Ts?akhstzq;#)"
        b"hvj$fGp73d(y!@JU_KrIqf_Co7Ibgo6t#ACZ>o?7M=2rnG^r^pxWVG=7n!yv{?O<MzSJ_rjRie#av;V`utg8>P94i|$k<KQD~FKdT0)L"
        b"|PZKp}TR61ynTkU@F<;Qc1a?pt-77za$eE=1&-Psc<(I<|^t7FD@l*Qsi;wAwako?LlzeoZb)RqP>jh<k+cwA?45kMiO!}S}bqQH+-lI"
        b"P22#T7lK5+etR}e-YZVJ6l7N8<L#|Ee(T-4UythV6@y{hA=8D60+L2VTw73UN9}~wO)=UrZ`0vNc2OAB%J!bbIS1W=b=K>L%TJVBkmZK"
        b"J>3-fUz^piS<>piCI?9Hu2E}!wpPzG7aCUQ$%$m7Mp;bz2-KFhaNfuvI_C{#X_`thNO)NaWWk*d1@1q~9#=1*n%{6}km|})bB%$lILW*"
        b"+{aFI0zhhU#5T_7E}?F5#3&$vcCLyyk0gR*nH&4Z!sZlX>bOsieD<x3--7qCO<+}+sDcD?+>+gPFMzJaWm^PApZ-gj{F0>`1c;qk2xv)"
        b"8#j>t#OWWAk#3<@w=?TbtbebW}PqGt|2wq*9n<hKNWPib(`5S|^Y!YVe~dJ;vdLuEEp`Kxe((RXzeS?C&+?ZLZQPY`OXKbq5`+vR$crI"
        b"H&QfKy_-|PF_jbshumWOge982eVIPL!Q*FMCEPZW;v=b+Ej8JP7sl87YTRQhlBE%2=C*o_pi+_!{?5|lrY3(JwO!Ebq11)AQfuS?nS2&"
        b"KYD<|Xk-FM(6az#@55-O&iaw^bG04Pu(r2!cp)Fl^H$8C<>%IQbd{MKhi!M8yQ`-;1(%%A{dn?v_gv*|im$1*G^u@iCtG!58Tzo2dXva"
        b"4yn2}Esfs#ko_)XZ6droCF;>?&yIb10)FT6$CXAI0h6;Hzr&nUCn$&yTg$3p7STh&iC-%Cgit=^ALuy*8Wdn!s@%k|!81q0Bns%nA5Gf"
        b"aVR^+8$t7wS<qhpWw0~w5S=>8R9COS^&NDgcjSKl9#m93c%xu`d9HP_37@$|F1M+mR0yP=||ajdDbytiPyirrk8-<LW8TVlbBQm|=xGA"
        b"Ra_<n+ft(Q*(Gksh6Fz{MJKP24HM`oJ3$I0J%=i!#4XYI*D7<!nrQGY5aQ6vx+Bzk3z=OPMdR^@W0O%?`~B{p5f7b42N1juNuAl!4`?u"
        b"7>W4#-6dtrt*T`@v6f7W_D^HY+|Vho|1;m!^kFM`Z-W3ng~iq$ipp#%jHfP38ps#>!=JcBrXd1I?4RDC5PwPn9lrlu-+SAY<cyrI<oAS"
        b"MBj_nYz6-(>riMW%=4H2CE+MbxwRYs#@JosOWm>tPLF(|(Il-{=k_+4jgyt$@&aJP(#-3t^7y6-4f!Ff0t=U<`eFQj7VWUeeT11#Bc|x"
        b"L@~#3@B?89;p^uki2E@V3bSS}fJrf<9ytA!4K~lhvDpYO@BjaY}V(`tuLmXZNdGDOvjXHh()>eEAjCGBNExl)=aY<Iu+r+7qPfAVY1<l"
        b"5)zI84zWiHG&c;Q%2Dr}>_h-Z;ZW72#nZdx7!rw0)aLoo{LKsuVw@<V5W;%I8@QL+n30Jmi1Ze1z^SGqT-L1x_YG2~+Q;B^$`?X{@5Ix"
        b"`9HY>nU9K6y~(JPy4Bs0<oY(!~PCx|{Uk@Lca1Z`L)sDrLr{3Q;fC>28>)(jJtX<b?$u4sO2>E_4JjlSTO&^SO5&mYR0hg5Xll`uFG{!"
        b"G#??m6D$4vxL+ecSK~&CA1YBOXi&}4%}w!-lNu{r)~b^qd4nTu7dDk^P#x<P3BvG*2Q9ub+e_7K+lq_Y1~+0X!voyO_Iuqa*w+}zi!4>"
        b"ar-dd{K84`AuQ+$pKdtLrz_(1htMf`X;W0uCF1~kVf8x^iWpGK5iy-VpuIvRM^osrxzpzlf&DGvF&KGIfG9H@t=DhjmIoiB$eQ}3*Nbm"
        b"+X2SR|ofU?&o227mwxn6syHshMDAyObvGOWYA4iPIcNKajVY<{H+>Bc<^7eC64n*iYXWHQuREx00T!4Hn8`SjB0FOb8PCnm931cs(a~)"
        b"tm(n`sI9BEn=Z|>=YxT`^a)Y<E#yS;kB+lQGPdvPH17+^@4dO*z5Q4LZTTSRjjwQgDW!P1y;-_aA!YZ|)zyt#3l)6~0nCRp^^56##H%E"
        b"h|6;;yo9qUyA3cY%8w!uiTC$!i#!<sMEf*x39~*ne_!)G~RsGw&~Y&wC&ttgG9ECy+w*F|GA_;P??a7ntIwKZ94c{sJ(>5}im7IJH8Tf"
        b"$5NH_E~iIfnbqpwC}MgYS|er=s90lBb&N+ZKq3PUBuf>dBfpFW6%7Zm(;YnbAmAwZnini<LJxs-uL$*)p`YL?t^a>i$A^&z*Z_Pk6ZQJ"
        b"u%kiyj-INXl^glEkN(*L$Vlfh+?rQcNMVS?TA|LNkqDf6yLu0x@2|NQnFiY~m9lv%WgVO?xM{289pm=Njfzb?501&^Z%Lk&z%jvey|r}"
        b"lc&9v^doLgL9^w60%MVub{pE+Jkm7lE-N&~8ET$A-8)b$i2`!vU-Fl9A%<Nr1boB&v4DNWhuQy~7(GM;+oEOx_<|ge#1F!GMzj$TEQiS"
        b"{GT@?=w#eF4)SYD;+pA4(v;}#yb&dBJ!y8^g?@N9ol!V2?mPEZ5yThu#KMazhf^V_Glq+RF-{Mu(ws_I8#GDszCJxykGFNw!oCY`589^"
        b"{OR4tky4;V7zQtT#6`UQG0H_s@lNpCg2Auuv~6HZ+y@RsEA)XFOc_-r~`nA9F<!*sbt_2cn`-{WO4XIlY}KI=;?_?FRS@9}th^tu-6r8"
        b"I-C-rERtjenQ?rPu@?b12Y4&gZ<06p}Cco&FbOSRrS28#?e+{A5qq7){qO%Qd_Yic+g&_%^EEexVHBf53|9U^&1^mkn262o0K37<xFQ>"
        b"ZqX4p@qLMW6cp5X;d#o{A3d*=cd??l+oXsOQ|XM4@OM@iIx?>p&pS@`zW;t#Wcclz@-`}rUtM0A9bDVgs9OX>+BsLN(@~?+3EjhO^P$7"
        b"qpxvV{sct_KDM#vV7jF2a*9X(ZUK{e*&{2OU4ljwPnEJE`{&@AA-M^oC;=4DZ5Zj%Q&k|AsH)ArV5BJB$@ARij(CLH!xA?@pFD5h;j?e"
        b"vb3&4_l<03e~%*w#>?CPLe)v`9EncHl2+G`w2tzg*IHeY*q5VYysCGFM1k&vQp;ii;-wSPTb?9n5Swma%YS);dQyv2<v@W<@S%zp3F@$"
        b";VH4%LZ(Y>7XS5^^%QlYKb)@1XS)Ut;|Ihl}6P(C^02yLfo6<PWkn4jYlwn-0vb3=Ph$4y)T**G4q$^EJ-u%?|CTpw`v0;6RqB4vRZ=b"
        b"#6OJSQ-p1g0qyFHwX224?<sdL>Aeuvomh#poHZs6vP{^_((W5?C0R_;1u!9b7I_f`X|N!ABrxDIC=8rUfvUp@36loZG7INN~WtKe~W$l"
        b"$5uZRn4MV_tj$epR)jjOdRZ@WdEE0;LxY=6ui+@fKNc@c4i7kd9fv0>Bku0@o+oK<YZ+<nU!3T~2JNT*n+Ii$sTPT-{#^Iz3!Dp#_Tif"
        b"k&gkRUw#PsTxW2gRW9e6g8T98Lf0c5|iU_2p{obqd_o(fi%IB<a84TXc^zsycP{G@n98hlIw%57V{t0Z$?jGDGM_4$0%{$2PD%HOI;v8"
        b"g_wH8$ez)MXBy(^Vxmt&iSHN_6o`*gqbG2`mAkzJA2Q}7}9P(sU0^%+lq*soulapev7`A@8v?v(4#)Nk?8hj0FP`{(QBp|;`nnvvGIj@"
        b"s&y(fQ&!<Z5YW7HI*zwvt&^pN&Uo)SDTL2?BBp2%?S8L8%fQ1m_?w4(<}t(<3OlT&O+iT@l(Hj2s{yzQx9hs`Md7+RHp@GRzZ&c~N-us"
        b"_UlN@J9TrH>UDu=It>p^{2anPr(02t*-6(A8Kjm>JMt>+W$Z^5*EpVmQ9cv5@u=>397h39NaORP8UWvT|cPGm3K)+XuCU%4O4?NRiZ<E"
        b"+Dk@WGK?DXM7_Wi9=z&5>T14z^XpAz%+Cg~mv+lcJ^rbn>F$@;e*xx()>h|-1zJs;a75R>;C9uh^`eeZPiyU>^QbyhV(@Nuib-|HhxF2"
        b"7q~q?^XUsam*Q+FCaM{hu{cMntnceakVgKYm9YmQ3kcWhsjAelGG3WY=5`;U5XD0qRa29|+{sBeX%(=v`anlj}bZOEv^{>BQVHHKd-0I"
        b"N$+OVcgFrsZ=2(xt^!qHZDm|eXYD$#d(9HKhX;n5Ga>Nc3=HQ?)y#pE)u{pKzVo^3&_T>DU;lqW_4<RBqq@Lod6`3SOoj>j<*XO>T&{Z"
        b"KUg>cK?J{bL|b5%Fa|9iS%t{$~;P-F75v`s@)FRzE+y);7|<AkfxyjJDPa7j>FycS&a*$tBXOON;3qq%*7j2)`LB1Czt0%gkmtjt>znt"
        b"0)K|A>;N=HEZ<cP=b=d6Ht62^9FZsUkM{~iE;jjPo~qE&(}%mR3$L*aPY1u@*@lOB@c^Pwk3DHJ&O%g{SozV{11A~T1V?>ZS|s{L>oqj"
        b"#cG6fU6#5Y4=!`N$eGUUO_3hKXz`#DG9Uz%BPRqpq{JU34$iI`#5k{=35BDBak<A4#B^oS?G5$aO3}cbF>=OtAi=`&PB7QWHda;F{o9v"
        b"Ov7bIF(rB-)KKJ`yn1Fe~@Y>MANVvn>T1BJ!_C-&PTT^Z55R<&Mbl34w39{JeQ+L)$$S0vvhVveLm*qFrXW~y0Wt#wHZuRz|<uIF>G5E"
        b"y+`W#3&LqTTE1l(i%N{*EJ=?1R)I*=HQW2OJ~d<Xg-ZT~Yj0y|S=A%0s<diPOA`{O@=@Wu}<gg3seRXD0^U;M$=cZf)}9=c0ia#V~obk"
        b"=#DVsfbTm;uh(ygRJV^x=(Vh!cv$aodtTchAgN9R%GZp!_Px=Tm|yK8VYCpaQe-Pl@&~ajb##@K&6C4CG!%JQ9n{e=4y_@4g<;q%(g+R"
        b"{iy@Ef$y$(?{A`N5kZ5K?kXpULq_;>gqblrCP9vk)_Yn)R!Uf9ycXh-IC!F8$bz62+AA3>C7Pv&f$*WYoSEyaa_95A@LnTBUriUBGtQr"
        b"lO*EoD)#O+k`}Cbdmn4^=fQxRH2Y~X<|SJh)zx44u<~N&bMvQHe*tD!SLW6<>LG!4e%R&QY!45%5ywJD=&-F;?@@`4f}@=^i}u^P8?WK"
        b"GT3LE6zQdO+ACT&2=&he@Wyp`kz7ym9GhcE=Kz*Lh&Qi3H2lpXh#viAd{)e33w-Kf<XdLm02L%TH{B0`XGBJa)k-G;vdklPyXZ|B8-1*"
        b"`9|0sWZxcZuoMR#qRt47}`BB?!fbmviMv$VuejrWS{$>9^vC@V&`-mc!Mva@_f0xCFkBB4NTX2JJ%W=>1y$|pbK8vXgyM1&>`CMq8e0B"
        b"T0=$C)pzcu*3~b{2qP{&-wA=XE{*83B*H`Z^FNO{M_=g^4#(2~w8C#Fi1gG=mr|H~W^lJV#@C21aCA_g5Tq=-nZA1G)TWTvr*el1?^+i"
        b"v_ox+`_}go@-at#M6$pWAt>ZDF04@N?j1Zc+Xc&L3mp42PdfgY<F_x>-~00y(TYR`4Jj(IgdEtH@{!|25yV(b9@0L6ehtSCNuDWNKf~W"
        b"I*n+ZROs$l^p1v5Cap^#gB`ZlA1#dduFIijCrcBgu3go&<>wvCZ{{Jx{tq-Z(Q%Ngwp<ph*1j)GX}vw^dYVgK&lwt9st92Azt}G}Q<EO"
        b"8E2TAscb~JLyQ5o98!Erfjz{e!Zk%%fs*FWp)67!llAKI1S=IrLe~dvSSvQQBfDg}=oOF%TM;kh~b`)O2>2W1be24CCoLH<F>8RS>KJy"
        b"$Y%TfCKTRu!wSkMIR`3TRST-a+rw++{a+z&-JsyrR!)AO=0wK)xu+ne(JVjuKa*EVlIoVs?E4Sh}qC{iYiY62K+8Nq0lEXjQ|BApyAIm"
        b"Y1Sh>uBKV-1Vez=r1puRp5fj*4!(8^=2<cB-}(P8IIZo$dzB8!0br>gahE7QiQV&rq=K`@^DnrRzE$`ceDDZy#<(^wy{5r3t>B?|~j{l"
        b"aS!mrxd5^!(4i<=KEJbN@WpDG@^_Rn3v>TzA>W&vu^Qoy1mEa24;iUTDcK8;WBzEjy#Q&+X;Qu&KCJpAu2Dx(+lr-p{Cv&H+=HBb5}>o"
        b"Kie+4SE6C5i$ea#>*hm5THlka19ZNZGBx@Q^<c}>Leo{BVy+gDAA-wR!FO<b?AHqbpt6Vt3R6N5>lt{m2V>NU+?{k1I^@;DTtZXFA!>2"
        b"79C~!^b84hPL4IC+d&L!G!8{_P-Q*s#KR6Bw)c(u0l)AF6w&cq9@|^jx;U&xM)4o0RB<W)FOGDvfY4>VvbRfGmYJB~3Vijj@Xz%>lc4v"
        b"+G`k;yg02b9KVN#^wdBQM}iF%pH<2$00%mkfV9ulID{WpuFcngN@LTL|ag6os@TPQ5B@YK09Hd0^S5Oi8KSCFo?4|f%(&v_e-<M}(Bj="
        b"K5WuLq9H;qEf^`>m#eocq<vFCWjoB~PR%xce8iyFI1t_PNKT-<yZB0oqs>d%Sz8QOfCQl1)^a8h{F8vz*&oWu7z?`U<?|*mbz2kLQ^x^"
        b"5^T*Qjd=iIO|5JpN|0rU{scSI{hR?Ld-*M#k7DGx}BTY+iUc|at7t}kO_^RiMw+p6U4>ayVaS>v)0@<Pj8<;pjP6q2Jf}xAOrI5BS2%1"
        b"Ep<sb<Ff8X6Ib42o@g>wHu%<g7H@BJ#iYN=uwgAcKH?Vyu;qPl&(ui~Yb#%|qX%woafr0kW$J0@$E(z|`;M8OLfqa}o=K3DycY1&b<D~"
        b"$I#zc-kZ}l|`M5{0okzzpT*<13>f%;$=4$RI)SGW_2Z1qZmnp2iLDn<DkvE!s6~^^mOA~j}UwP~;FR&Umnge~js*@?8kbRVY>j^g?7M^"
        b"-agYo+%MS2$IZkm{uazhR6Zs$FpDG_cQ8g#$Rj1dnIpy?lVGnBpP*z@qXeL8$VsldqGZy7D0@Gi!R=uO-pB;1DoeyCac@leC5kT&&lD<"
        b"@?I<;|w5KAyaA%A9Y6r($76{RZDU-!h%%O~H8l|9%4A7)YmCiOXpHF*I<*j-H7PC4-SC87=NyDnQtJqZo|aSwXRGZ*-@S*Vj?AZ;Lall"
        b"MdtWTDNy|BzPso_3qcRq59S5dtgk~wKQ(-=ExhkJ?oZ<Mt_BA!^-Pz3QSg>__h?~1;!nIb6?fzl(g`eeV4zz>s6j%;mfHsSU*r?VBKTF"
        b"@^4f2Y)91dkE%R`2ls#mtqjD3TPYp-Nk6lHL9yRN$37=NhBi@1@b}!$Eg5e7DntBcFb?wDWmx^vcsHk^hda?&A?t18RZhyyVf|Ho{B_e"
        b"*p(WoKuC?E{(GM$HwtA=2QUaJfgaHRSj!_(K4X{trX)DAXG}QCsS?pAb1h-_|=5Fhi)Em|=Axv1k3!%;+vr(_#7P~X6?~_{NZF|qE^Bn"
        b"xsyP;oo*K0p)$3&9>Y_r_AWE_)pg$<A6JvK1MyTxI*J7F{(dAO8YeRy|v$Xm^)A_e^}bmQh#RuP{YDs-gY-81a=<UOHW317qrKVBa`xe"
        b"ECO=<}j)qk9ipTp!*BLww4gQlYLEJ_H4z?_Zta^9sFq-2XiCM`ufV*mjIGiIn9v$qZulSXX!z9;W_iX<XE8@iW$sn<(xO=SJ5<o@fj-3"
        b"#}*gjoZU(7qPO6`_!N%RrKy)PbaqscZ=l$3|tYsdUk#&L>KTzi@s{k@Voc8KG=3X;^P!*;ZnJF@E-Kd@dcWe${#s@=-g9(`aLiGe}4a1"
        b"l8u?V<Q$`UyxZ5b?zM3JhMtM$#$({fx)JbH@hVSxvCK(Hg&w|jvvaEmHBe3q`R?+f0tT+{4k4b}-PWC9K+0?K(=##u{xEGhwFL>Ir@Q("
        b";g7-w{w&@2|N{05s)u(S?WAj#Gg4M0Xao-0rox&MFN@JVGmSkp*+&6CQUJsLxC%ir3h6^;E@PMP<+er_raciepajKWx@vEqn%$vSY1$O"
        b"s&YWu9A%MHI*QpDwqkA=%bT|p7%8h5_eAMP?6V)`5TlggD(0Ey@@blS@I)NsMWD@boae*J782$H~m;D6hk`M2#zIkIt6x14J>PV|J;Tf"
        b"97f?_{%~@z{E_5vbyODo^^bQxz<@erpG~QQU?aP79Z*<wacuZe0Hzf;qjrEja^Wl)9(u=lpwO8s%^$tUet!@X-a{J7?Ht9>nOd{12Z9-"
        b">$xDWAn(XG1aZXZ~+FP0Gr050$ogsglNEs2@JAPkM=acydt~~MJJWJP0-MhR+?8Y>~#4m@*#_(hq*Fy!OfWFy3ToACg^BPP6_5L`4=ij"
        b"uH@ZGsSb;}wDxxV=^*<<;aYps$z^mDCvko_Q1!lNJu=3=znOONd}saoW%cp2xhSjTH6ZIATQY}tpiABWn20Q@A7d#uu1kCbG?NlIfmtg"
        b"I`Cc(<1Ah!<kWY8+^2Q4|TOR#UeWeJJ(%E?1ldGVgO_1)nyC0KN-JzyJ-FELySzV5>qbmA&@*(N`)8Z&kxz~L7J;oK4cHO5f%`SSXwIv"
        b"GLAK{<BO#w^YV{BTNv>{9eFvfBMI-I^tFhhkmABFcp#d<O$&topAha9EIDvvvLqFlG1L~l$ErOL-Gg=IZ;Ikz3!n`qYwr%9MpbvPPWoL"
        b"G;Ex=t(2?ya>Z7CANT+`Hg&^V4fV<muJO0(@s9cJkGm59wKb2_=q$h@Y6FOo;)|dyH<W&T9%Cx>#ZvTPyM%F=$uj;I(r}P9GB<Yy3Bt?"
        b"++{=dN_{p#dX2SZExW5=|cT^-};3+VZZA;eO}vm__TBWb@Th))^EJYew#wY2LL9^C}D(WxyehX%Jd$Qk8)&Q>~ibmA@Z@%e?zpe7hH#0"
        b"^ff6w$Cn6#0OpC-fU-8u2c1`%yAPbxQ9SG!TE5XewpPFMwW8_ZvIpYWntQLl|JeD3dzM!>lHdGoJa<*GTUl1n`}@WIqkTIE`+0Wr(?c@"
        b"vJJ2)EX&CEX>cY_2<&9D_5mrHE<pWJ9D4{@~R~gPYDLMnBzBxA)-&>gMa!-)ORSc~sx-6&8nbemS(}|rdI*j5PMVerUB%?dv*`<lEy|t"
        b"132eBQzsq{BEll<xx=vr;h5{@QZmK;Sa?jve`@x2`2w_n7qPXnBuiQc90hQ@AL7iNrIF0C*$h1Wm>So!(_V<pN1B{b(rygDi~#hqH%2d"
        b"Szz<>EuhM_O^e3rk`6CZp40iVnkz;U>Y&oth};&9&%wU@A!F(Q)$hSpVzra^8ThY9lQj4utyP)$Nn;!#aQPWcren6_>CGERD%!G|u??c"
        b"K24-#D=Yh8*DhhSna)v$-_n>Z~qQmZn=dy`a(^6%BlOC3Mh*IE#Le#@A|0O+5b=pQB8l@{a%nuSZ3Et|C#dnAIDhJBeg2ol{0YlTjA!+"
        b"-^>1mPfglktpNY`ecj*SC%EX}izuJ|k9#mN>OYNXm)StrOlchX_*Qq<`owk*x8cBwvGs0DHU@e7Kfq{vU(?~9V#<6|amPnN^LM`zubcB"
        b"i{f^4}X(i-Kf$7`wRW70aGdl%)RP~RCodIWZ;rATsj7s|VPpM`9Oj<GGFX6byza1B`qJJB7{hzwDsKmg(D6^YD_WzFgkN*qI>DGpYLxO"
        b"p)D13=CwCPukKCx%i-*LL2si|&VF$K;fo#&(zckO%RqPnDbcBjRBv5fyv2Rt2<A6?+m-{^?VnXKK*Ox)nJrJnHnL)jnvBk6Za2FRHW|0"
        b"e@GJ#eM^xR((BrxgVu-ha#a*MEl6WxTkee^9Fu9nFAxW_86iyQbA_x&=DVk#kNp?A0Hi2t)Ud`H^Mcsj}1X@F==F<bUn3k1n*I;r;K8-"
        b"@Yr_ZfmFOzVO7sn!mM@&Og`)fyL_I>ZeS9|Hn}2=bH^~3GzQ$B!dTKPZ$5s@5EyA4(gxVlXRRJ^4|mh^$7va{%h7XXZ?Qx&%mtq#{;ED"
        b"s2SGlRzwD`+jlZQqV8Ds8&Ab&$F9dPvU4*~dv2QHzyEL~X?v(~lJMUb>r}1P7dz8W=HE*1e-D)m@_=tG$RUD*T>p<^`lYh$d3Oqj_+!9"
        b"w2mboc!+&LE{~ask5>a*vB=f&NUcvta?J*`5IsN|$%xczF=iGu}omMT>d%VZ<Bd(53gYQIiI(qc5(An<v*RB}PRFC5KHEpDO{Br2qVx6"
        b"P9HE{mHRQmn55{Yt#aL50OB-bDQy_kMc_O#Pt|J^(^{m*}Zv$BCNMAYq|;%__z1rp4BzQq04AG?g4f7vWk0~zT5o$%kFE<igsELii*j|"
        b"kiKI*rIXYUuEtEVygh)JFfQxRZ2Nd%XBq?P@Jq4Vcb1@$V(bx)0=)hvK7B`gdo`&PA5_30zN@{SElNOhrK~-+vp*3}rL^fxFy&b_~vB{"
        b"9!>QKtRNQ{!5zkl?vzIDgPdSh)w)>HSpieKli4g{|U@%1ZxXI_lQob7kRvkqsJXCgHL>NN}_kRKOEKijb{>PTg~HpGM-VVzW??^cgXai"
        b"v;_E#@SU=Wtal906|XYCmR;=JJ^j7K{QKc-RyJ5VL`41bA1W$j1(9jLeEzb_`r98lx48eZ{A*?~1Dz1;f+os9|NFm{G+<smytXjnY!_%"
        b"og&kVg;$cmjL)YmRk!nNq>eic*phu5CszZv&_Tt-8M$7fbO>fpQ*l<u!xRaDo5ObNTPqu94>d?uv4|kPu|2xW<03m{AKkoxM)D>kseDI"
        b"G%*7oUx|LHgAmpHU3{Suq|_pXSUKZ}y2d$eVMK_4NFG8f6it?g~%4ob@qvbu&PSrB#B>Tn2ZaS3=3VC(0Fb$ECw2<y?%GP5!Uqz0FE$?"
        b"X-))t9M@stDQ6^kzqBEI#2l&Tc%C_4_!7khM)zPT|RHS|u@PyG@L38h>ZHi}1faxR>{x-axszDs(~WYSK0!V@atNGm`?yO_IP4!%AK!8"
        b"vWwkvvc|uiB0fr7*5fmi>1BC_q4_BQ9Q<rI?<0kD1?`s5Bo6a*KZBw3tgQf^|oWr_`MEN@uji*NpQtge$UH4`0Ib<Hq~{^AKkf!%O>of"
        b"D+{ze&wu9pcHO+j`<p5pL27S9{{+HUh%w7JN8a7A-eV0X`5kk`)<$pBE^jhWd0uWR*lt$r^;Mnmr!M@3`R{G}Sh!J{df5+?7Co|;Pp3a"
        b"%XlcF_;=#8(`xOEQVgahB0dx%2@bEPqx-xU}oe&*+9ZdEj!OxDC|HxqGN>IOT4pP3niM#)+{%@<Zz{o=T{ODqbP*6t~b&@poYVjIFi$_"
        b"7pb{lL{qGO^7j)K*4%I?l~p&n2<=P;}a;$D7HDs^S{ByhZCa1EzP_bVHeDIj*&Y5GhIEpO<^f4%H(Gag)7WwB>f;Kt~TCB;p5a%<dlt>"
        b";Z}Ff?X5_gy~Z^5w<1Ku_;P-z2ALX^Pt~Z3cMLGBzALpwl8G<9zvy9>+qC4HkEA+cYKX%VNW9m%X}$R+=-!+-me@`_vo8m8@KcXpUIpF"
        b"KcZG+o)$a&ziKyFeNCQ`<ttQ<V;BIypVv&KWGD2QX<{EBPo`sh(mfPUKO1o09By>{S^`8$5%wm3gM5hh*;yI@&bXTxvG~fRu@j>Yg6G^"
        b"n7yb^Vq4nOrKC+d!uQ8*TueHk@88{la-8Vs<XF|z9vB(O&1j(z-Wa4?uDF3?)CqV0$M-|i#YswfX7%Y&d@I?XgEzY0{VE$gs9(FXUccg"
        b"<MFPBu$qg=ld}>|6S+<N#%avwpPw&!-ue*;nW7?9by#5e-wX2^x+idh~2e5}n(oN#!0BfxY=iUh#j%}1VB;w+#8c^4i5C$9XnJt3iQn>"
        b"42_oP;TZodYXk>@3M4;oMwqygVL#1K|}$jq+WKXvY%-RO!OP@rXbdVoJOsH#!6uB^6g&ejguwo4T1wf4Gd``mEp-fq@bvBps^=qTIRpC"
        b"8FSNAk{gG83FuEediV1b60KaHkeV*ApKQr-6G{FkT1Eh(PCFT15T$q)8Cx5w}Q+l%L#vI)uBgKIXyvaqslWnD>3@FU4j;)Wm0CdT?rh+"
        b"cw$HX_ZwkwaEJ>q{td$v5Ac<0TAQ82Jm{V+mp%5lE7J5vmP|oQ|ijts0)e@s&w9jqIhO=xalpl?lS&<oI+bDsysY*q}89zL?kkrd_(W{"
        b"VspBv*5%W;kamq-xO<@t-A3NfUnb4IK%MwghYMnWss3die|lhLQ>kiM9aOi@IPA6>jbhE&HiVn44Ib=QZ<lCY?SjMMx{bN((yL<R<(`|"
        b"X3vFd})C+G$%D~U_oXqv7?28YRyGI_xtsd10Nw8*o6piM9mVTRvU-;ga`2P4@e&_wR^9hQE8*=e+zekAEElDJ7FB_QT^o0-o297tNXqn"
        b"!sURUy42e+{`GgkR7vP9Kpvn&tQ?(EH$79-AO0sCfFd)@xZaM>Byd@+}qed>6uKTvl_A^wERjMb5x2h;m`P<-M<(0RXvf?l0yI=|$`0U"
        b"siIeeku>r1Z~U7v32oiw>`wVXnM!^wS+1Aa~;FBudBPC_~UrU04&2D4D3X)q2{zLM0kDu?VeoD;smh%`r1kJmjcguh%XcT4pWf_Aa$^T"
        b"r%iGgXH=peht_L!&zN3-5RgI2r~f;>}F=^WEtC>N?tnDQ|;a=#7+l#v^&`idufx>;;Q)mgt&cfY)%Q#Md_x}X^b906LU=1+q|e;V~LRC"
        b"Dr{f1Nr4cvHz!KXC9AlaexpNDT&7;yuuNt<b81_%AS(kJJ78Tf_&B+)^~9-!IzO~EiLBk4&m(3^2bbM8FIT^t8~{g7%VG5qd-)`ITU7j"
        b"9BO%2zw4K4<(M9irUde#I-Z5Mc4NI@4HZOJ~*BHfu1xgcQwF_LLP-f1<SICW^EaFCn&}dqot12yuC#^TA64D8V>^KpVUpOmwRNB+bqZs"
        b"|WvWVEkO}y<bD@VpFNY%}VE1WStZ;fSp1pV?w<QvF%lG@YR@+&*n?~?4+?(|!Kdi8VEIC)`pesN=EZH~UKST+bqv!e{T-l!z<ZNd@C3_"
        b")j-F}LkhRTIzC+$9>uPiwat9W=9B>Sc9rA_H8+P^Y-Ts&P4|d}9_ru+sx)tFgPB!43(gYI3}HX#i*&njWlaAD(Hg?I@`pndQ`VmKKj@&"
        b"9xx8^=0^MaVD6QFwcWXP@)_JAu%Ift0D6v7C-<rSB*~65hLMo?`*jAWhuq}ayxGkmaH$@#6&p;x?W-5##X%uq~)i`{Dzfs>Q?m5&r=O_"
        b"XW?sAe|PilFK>R0sSN#O1W28W<WYJ!Q&0q}^9)7DFtuGN{BfR`_@OqM3bjr!EgMAj_E}czAW^P2Z`O@DY<#g7JyXHfSz2nlwq?!%wa>%"
        b"DjF(HmJJU;*AeU9UmF2I|;H2H|eptgUH**3A6jfyxXH4yJ(o1q0t9zgceOP$mWIQlDJ2Nu3(y=_hI@+mJpw|{ucoN2H;a3Pyn;VN;gob"
        b"i*rO#_t3%3jDjeZ!hplY3RSfugTg88C=iO~d4OAU2_sB$~+T${3!ejq+`ALSvMnP6kgMQnG*^pInh3#I9fqh&X7lH~o<%WD_1xSoa0%)"
        b"Nc{wjCfZQs`?`K^J2|L0jz>Dw)QOrm>!8m1xDpGT3{O<LlT>vlvnBU@zPB-agz!aY^aCrADrHN_=HY+jAZgUq@`o+OhW6X1g?#Ier-g*"
        b"d67#XLGj#1YVuCHDM2$IMA3m1(qhk^G0Tp@!W=bSY%s%)L_c+G|)b}P}4zLY^&`osV37~>q_yf#aT!SW36nYz9pNG2_8<MBG#D#NDgWP"
        b"mq^T*j~@a>(1dUkD;KJmOF|nX<IL$@*ui&2FULfA%4FEAyNd0Ja#=7dhS;~S(z*w{%`Xa5@_&vlSB=jch^>|S*A4s2&ft<S=8YWa>85p"
        b"2>CKcy2C+#XL@tom8VLxdQZ>IS0+SRCaC|YyY+`MetjukUiZiP+Fvg;+PNyZ^u{^fUR?n6iM&c_A(FqcJTv|tOwoA_UTlM3<*qJ4prmU"
        b"c1_+4rQ%3J+55s1OI=ePqCZ?<;#I1ufNmyy3plej;H)sKYLhs9TykmrAhFJ1_XFAFPQ&Rhf&5>^ny)Ufiz3_31;NWKapM!?r;xzHr^Tw"
        b"LT}I%Dk}wyVgrVSH)GORj>=n#ZCrVa)?+f)`A^g70qbE_8V;Kd0nJm(NtbmW_KGcyD5Kzx4l_>Qo93tUUmmMwKqH#wap?V_=RG$#SD!!"
        b"gX~qCQR!(H_6!`?&j?i8tIc}58kn%J=h!V5y6}Ir;7;hl%+Fh-_<D2PI{Y1gqV`$Qe^S9?{LAo({XMqn?44smFSzRut5s4vxZly?sFg^"
        b"|HamP;Pz;{JrgyPd#T!d09pp725VZU+iHhqN;q}x)uqF;S={3KvJN17WR8c-Opu0~J_p>HsMn41=VkE`&<un&7i~zwgB+2|awo~YV0@P"
        b"s2TOj5fv4j%Q7%G%(eA7D9n(raIc0CM{Ow}2+x8;10bBL+>$JXoqWbukLi5Iv*fa5F_17h!e|l<Qd4|6-tJoOit+puVEasv0R@Iu7JMX"
        b"RanA(Qrn_H800^b5>BIrIa!rDjbx7B@qnGkwdzBs<`I$P>J?LZl9fkI8uXsAMjE0CUp#^`$|&Yt|8YdiZ0eU+xwS9W4A(o;!bF>q5u%V"
        b"4DJ9(U(CsxX%Td#ra{%A)lw0Zf^J+KrWP7<!|NBJXMz>zs6?+r-@`6Pwnxh-#5zZ_#sL2J?zfNsR>fgk4jzA>0L>ECju0nUfZN!{~KYM"
        b"wU&zgD)x-94pcf=daHDd^hn^+kwgiYjz=KbNOiG9v9b{R<?FoqrB*!3&nD9*y?6vNiU+fDXRxegJ(8&mnKlhvOyVDi}Ca>2Bje)aUs1Z"
        b"PEfh_ZZ(HYoX14IOp9G9OnR%VP>@~-=Lj3Q%jlR_sc)jner6W@x^7A?H>ze^ej4T1;0+KFN}l)nm*~IfQygY{E!39pg#oPb-U)V}WC@t"
        b";*Wsib{nUWC#UaxgxV6sd!PdH6dyP@<;+5@{&S=_(>Pt*J?)77cZJ(dreuB!G%^HTPt377X!O=$GvN-p2c{>q(l>nRTU?vHXW8PrqNS<"
        b"Z$EOepp-zHy!S0c9<5qISnL4JHx=Xr|ia31I%Xc=s+ooK788Ja9*mDIPFO%1cFvzb{U6r{LAIGwXJA{HbhA~T_ARqke|k^`QRB#o*g;$"
        b"e|_7=$?^*~G;ImRU^{NI~k$e^+jO8JF@3*Wg@>mckwBJT1XE=h|YtE+UU_xO?Be!2aTo{du*@XAh*&4TWPs7m-S!FdCV3GQL45T11do0"
        b"!*h0zA2_Htc`+|Xm-_Dhed4$6|c@q6eHc0CR9e|cv1V3)s^MctZbyu8G)YRl8VCkddEaUTw0rZE5KP_&Nle9v$6Klg7TpzX=?AgI$y-("
        b"+Za#cPV4qQH)l`xrVJ^2(cJeEAT8j@iv$6hP83ow>IxB~t6@z;t=zN~h#R%c^6n~{eY-G!M<;25t5R8xo}$3mE-Y;;MUMcS&BvfTcJE$"
        b"{GJW-E+<y`ajdmH3$yV^bbRL^=)p@$qx03rNP7%69T~GMjZ%1DrL>Y@A)tP5=vLp*GzT^G|SfY)|*c|G(RL(MTDP0qQ!L-hF6M1BPlVs"
        b"BD@@x<o-3N_)QjgB*wTSnFQwY4Gfqu3O?{$o7_k4#|(dl_}aVKWFL<wH3y0Ne9_Gv;O|H;S&61ye5zRf~sR(7ansuwa!iyn4t$Jwh#>i"
        b")|B?kc@(_--2*TcU9}#BtubqKmyj<tydg+gsKN7Nt>TTeiq{_j-0FnN9Z1eX==#SUJCt_MSCQF^~kf<3N4sH=VAM9<lFBfxd?leDyRv="
        b"q$U^_)b1F7>n=Ma9K5@onIth`#)zxFo)pl8Q0>|ab}Lzd-u&yTlJ|0B!DK&U~w(T{?_W!fyt7ZvbMpg?5qhkq?VO4G+o@Du#}i76hU*v"
        b"bu+_BoQMu^yhIh5w+YKgo~`GqN1}k2?>a$on*3KO<(6n(`W#9+YJIJJ@$*}J?A9+bzHZ)4+Wz&YH-GT}ee8+;N$C=fBO91%G1SPpfU$L"
        b"Yu(sNzFI_kB+UiQ&Gecz(=e~J^@6jQ%>)W#+vj@Y)IeQlIsYBsi4x*qP35nXw+_|$6pA~$Pw0o#zU5m!;E9WqDZ(c-vXCy+CJb#lh>JM"
        b"!lUtH}(shHR?(7n)h+q3!(7+9JdoZ?7Zxw4_@HbbqP*KV8{uB!oDrR#dWsidQRcEnv)z3<#GXD@rQ!q<<v(c%MLjzzKOJw>jdgN_7fB0"
        b"e*Bo^%G*N|LO;7Uki|F6<h!ipV>Uk03<$+u0e(3*;Mdm=21<X)aX9S39?B_wVw{C*odm2^2h?+{suZ2|9!eOw`(_Qq?Z1r>@Q`Mp!hWd"
        b"9%V)*Ct-sD4**xjt#Rd&RVqE(Fy~tFB>GY-9`5CA&krFU#fxnG;)0lKQp~BE5kMe^rU$kCI&0rkiZtFx*&dUHx8#wjg`hszU96F`X>e^"
        b"Tc!qEYgp55?4eq5Y4yxfdtHf0GF+zK%;sd(&jKBg5lxP;*us@sQHjt5)m*1GH*<6=$t3{GU}hvwht7*|N5;?Nx096_B%CKou15r%d|Q6"
        b"`8Yl&0diQeY)q*!JnxNQCe@%w__Z_P*-WDDFZ2Tp516UgC8JDqXoNg&gZlrc`0Rywy<fg0>oAeT%i{UXJkdYgN#tEHMjM%4p`N2uc842"
        b"8gS2*C>;yqDGFX;4eYSDMTY`q!9*sC&kHJusCqO6lXVQJ{%dfLB`j=f#k+Oa)U9;@R=(1q36{Rvlb0#!#@8t(E4XdjsyuIU(^|95&JEi"
        b"Biy;!BIO$jHT&`m$`odM3CffkIzJKsMyz07J}($Ayzr1a)nQp~!_A;YnyqWLI4JyIId*5mumlN%Ok%l3`4%0TWd<<BNUU{VMInK#;G>P"
        b"boZTc5MmEqsM+e)U*5zve%W<Z(>5>+={2r2|_f3D57FC6=G&rgFs8GRND(AjXGA?(83|TFn?DMG{HAh+0LG#o$)<b+IEToA$2vMfby1l"
        b"_hVG)YsV9T)3BkD+(u;b7WhE6fX%q>Jmd7Oh8<0LbcMQ^^n1dN7K}3eaJ2Jzd6G5kXb=DY(}Y=_oh3#=M8zFHrioDU?`g7$&Q+^A!_x#"
        b"v8r2B?Jx&l7Oolm`i<eqwm0D2Lk8!e9z80P*xK|A>Cp=n~&eIW04ENmjYsGjGxz`gOC#%22{v7aEIns9M#xbB>xjH%@&W@@z(n8x-=Vq"
        b";7k-S}9vfEmRSKCVI6k+jR7SeiNUq-NNc3Sqc8B|dw_#$B#0YN!(9uJ6T+RH>HZAgsEhzGq7L_l-l=%6!c?&_iIi|)heU}PLCeQZVY4q"
        b"No~Wgg6*JbQSpz__ZSo<84q>;H)5_VteUj4`n^2CKVSBu3Jy!lo_+dsDqAkbo(wMmVt;WL>goO4b&XWS}ZDqrqI1MR0GWyH+O@oOx}ji"
        b"4=~_m;`B@GYy~Z*;v`xHcrL{=C}@BLB+e#)CjcyZDNe9)4Th|wtv8Tq5oA55Pw|48I3e1y{AbiV2z33&AqBcgpw^@8{fnt`-)9wMahC>"
        b"Nj<SzjkA>I^gE2%PC&E4$(_$4TPJJET3joM19?eytu(=BAZ+=$q=qVY^4xkRq;@L5H4wQxm;#Q9uz4%-n7vW`ZhZ8tJmVGrHR$EL5l`I"
        b"zB=t7Zzms}6s29)UvycmvvX=VnOfX?F;omuZIULl(IUPhNMy$ZYDV>Ini<}!wmxas7kgj&U42N_%Y&L2v_AN#~koHPvc)@Qr7OpY7e_j"
        b"t~bnQ%e<!jTM7@o6X{MTRl9jUILnhM;49u2U;0$TV3)4ahMWlig{Vx>)0J3F+!RkFES*S=A0n;S0O-N~{RtLyD+9c6p-BiZX`$kRY(f<"
        b"uFX>{|q#;GFY?(L_0S>iz_A=RAn_L$&CPh};VyKFRz5>R+5BMRIVr!H>r-*<~IK{x0rW=S#*szDyTI5&AxviY9>n`R_V!dH^TmAo(-$m"
        b"O*{B^vA!}mkg~nLppm|2{5s-Vw}sab+oa^A;Vd=UadbzVOo_qi|6a0?SZkxo`hW1$hNOJ)2!6E4wBY(z+zbaLS6?g*xiJPj7X06THK>s"
        b"%zf2vhFWkGbqFfY7cHXTDUHWefJ9#;GsGf1Q$iu=v=~6h(i5r928RYMtu(M*g0992+J4oZ-KbuWxeJ%d51I<P;cN3_XS=6Gwo#KOUmo1"
        b"#G@m2VQhQ*axsmac+nrT!iuv%SGktsgA`gjGaqqw}vC!U(Szl<l;}~VRybipdh+g@BIeY8AR?}r|@a*nhzJP_Za8H6u5+uQsKm<=9f+r"
        b"z{$At%odw{s%?yk$Fy?gI--m~|a`MvXDhSlfH{O0fZ0^C&HRd>}@&sA4qBQCF1;^vx%16r$l>xxP;+xjv}N3!Z)xAzy0^5U|g@#ziI3i"
        b"-gRv5o=|5S9Rol~ozTQKmHW_~5h7nMAOGfDFxl8qou{#JHcMJ*gA3-k~3o@We=n74anGMcMax(Y{BR^|{Fu8~tw^ep2OMt8AN5$%i=rg"
        b"-hkhu_Fqa%!r#FH5m~29yd}7m|bHYg1(B=Tewzak<75YtK-gfa&@z=IIC~p>SN7jZ)A3hSN0|xH3uavP5mHkyx*3wdG>mEuIq3&VY%^C"
        b"R9ZV(X$POT#s#(p66ZDHN3YVA*UXC@(g`M_V5tH+bp;Uu-E0<_Bb799WfZJlhmebT1{~FibZ9FTg~kz=2wzn|TPa$$n>5qI?yS+(>P$k"
        b"hklC}lw3EGP_H<<cYwEF@y^{FX%^(J;cl#tL@LJ;5j}sOeXZF)eYgOam(^ugwiFDrvaSKynJqR3K_J#3dBQDNn=hGk$;8Z!=J2%m<a<<"
        b"qV&FTSH>*Utvx6iEZHqG`Rp>}=h@}lazsBmG&(_W{&8akUPE?7hIKYjd=k-iID*L&y3I!f~2f7a1YGt>SM{Jx6l`7Q2dZ*;n$H1<oXuQ"
        b"Tgc+q*yU`aH(T>loU<{wb`yUHST-`%qNaNcP_qet;<?4U2SL7_pw!-Q;f6mKh`-GPazJc2#IL;YKgSDaBE8HY&F`x!_avy3e$YN63<>$"
        b"tMn2-WfL~@mS!$-%)|gYe>R*zMK|$7nO=)*xx{T(fo+pU1A{N=%UK<xu98@_I5Q}(a`hhWy}lum&K9Ny~~i`6!0zPT8pcDi|YP6=0?B8"
        b"Tw(v%$V1Gf$2S1eih)<-4>33ME#~A^rf^i6*)lQsY_^kNOa%8J^FyCTz-87Lp65B*n>sn?!#{)_F_H#xBWzDX4BQvrmr3)Y{p*h~8_JZ"
        b"adEDRVo0S0)_3;|V^$>s$aDm3f$?!aR55XX<Qj8dz^}W?DWbw3VRN`zYa@X{g=pJfop(iVItahbUT)O7y&&bwV_PjIeuj|I4yYb6y6wp"
        b"39PGleOSrgJXPBpXG16chl@Wf902|0YJfR%U_CS3H#4sO~IhY@p4X;<oV2>jV(Qp59YU~F`{cSK?CvB*u$JfELNFv?oIR&G`G);1L%0B"
        b"Q^#q;%6(IKwF@I>nvrP!Mi?aHDTrl3#p0o6gRdKdZgPR;JyMcU|jwy4Iuqi6wDn>h)YnY#giNuIW5??frtY?l7kN-JUk(s!cSx{5pEzZ"
        b"I<#r^uzE)Sn0#v6Ng14En3{AV_{t7dP#Sq#?7v9ZsZu6Jkm09C1-Oz*8w^48nJLhvTTd8mUqlO1*at0eQM;k33r!&BtN4@!BQECtG7JC"
        b"eP?teNVVgyDmXXe7t?M&q23%SXfGpT=um#b$Cb|`9lIefE(!z6^y;_SmRNuxU<$P)k#4xF$)(YY-Q6s#vvEURVemL4<z(FYCWc*kQl?t"
        b"-8qv8qTT=Wn#f~_IbMhcZzB~T5Nx7PQmO?<vZo$<2#d~fNER}w<<DWV_|75O;Le0HtUMYx9l+!+@fj$!#B6+(Pff(qA>$gLe$%CK26jl"
        b"QiHkBjAab+~TUQ#9J83?+bYG*N0VH^=Vnq4(Ty(QWQocNIOwaYD;qEh>6VPCe!yz2on*6PNf@jFYeTS2Tn;Uc-;Ye`s-J5kT<!|K7~>D"
        b"#Z`j>Ch)*u?Hr!GdpK!&-0<5jJ}nt2%?g5fcqb&zhd6Z5{oO^K}o-*RwEgZMosW`yTeUtTW~~y-nZTzwwZC>Ql%=(!sHa?PM9nk#};&e"
        b"enOWfZ@Ma?U<2kxcqaNoEml4nVM*S!=r<uBl)+xfupJmRDtC)K25p$Rzd54KHR~lFA0ky4>|WDI8^v<DjjH@8Sn3_X`2{Wm~CmVom-q7"
        b"EUI3euj^3Sn~ST4rq&8qGHl27B?XR7)$)2Koqu$aj*PS3mo^-xIXAM1>eKw!OLq)G>>D7AfPiLOZc&>tuCHhDsbdEu&D-8rd0&D|Vd(U"
        b"aco6Jq!ui(c5Oj3q%{#X_{EyL;u6;nL6S?(b?Xb&Z*wjdztPSs$vHNsgEoD1S$lG1MGt)7)>3&Vs$dOS5cRS~HCeHunw%mMF@wt+Zp{{"
        b"b3ay;W=_fy&1z#@Y5<>q6K<uDfwr%nAr;H_Ndy_=)&DUgt#zY>EBzviQottl{YbI%`DlOw6K(*;8SmBJgLDW*rcWI#S<HgS5oaWfX9Y~"
        b"1T%_u{*(hFPDxTDmc@j%5-0s%mV0mws-Ov?ggfJeVvgEgo*J4IumHw~CyrI_QydzmZrd&br7vpF(73)G=EMg4-*w1xNnC@t!tab#{pXb"
        b"ykXA$MbJ)^WxHW>X+aE3EhP$Yb@{1VOBKdl82Lpm3df5ihxBC@uTt)Nvc#OZZ4WF22<4qQ)w?Fk=BQ@nuxbaW;r254Fg4kfzk`-V<%r!"
        b"c^*f&L(K$wf>)~TY~VhbS%7B574?K=`<_3lo>*B9|L&=)Stm0suGYu%zV`#Ay+1r#186-Xy`$5FF+kDRY_2iQ$j2=${k6twucvg@S~4M"
        b"P_0_otig{4O`i3oQ&QHzGoGe<a=eEH%rLIBH!C}U{KA?=pQ(kX1Ou_dPIPI&2;3LV9GcLH0SarUAp$f<8(qA2yp&(>_M91D4JL$4ug)R"
        b"<rL?UBvZvZr=ET^%YRFT`1+y%*FRHk5~x|5jn{8TU^TEL$oM-Jm&CJNyXo#iYtWDW#FDOr<5%8LjQ{-L!@C=6AZ8#-sIo<J?x?1`c0;z"
        b"v|#cpTw7bw*gx)A)LutHV@U{rw=|9{)k|jPtiFjfeKC`QPSW*Lh3Yol65oK*uDCJi}s=)}TjAj9uF-pVy7il$-q0o$lSnE%t@bRiO@;_"
        b"j1Z)O_zczawX$@lk?u08{DTu;FfC@mXDBs==_*WIm>&u0p|Yf7&=H<>bOaQSwEqWxT$=l;+J3Fo<>m<e@a~kwIAN{2LHbN8QNfvjQ-75"
        b"RREAVT#8K2V?Pud167K9s5C6M-bIt(&48zRc+9!Bsw4D>Yb@Q~s+si_$M}9JbFW0(+*R9K?6Yo&ptA=>*yUaOMAq49CL>!@M{4nJ!fc0"
        b"qO&P+u!gJ8l&dDM&e)9G8)>WWhO+SJY6I$mR3ogLvas5h!0N^P`Ow*(CUgN`YV|_BW#cP;pT_5jXYjgQptkR8HeSO_Q?Z8C)>b`%o!RD"
        b"0I9CC~2N_0Kvr5%Hld#J6z%30CTJg3?L6<=i1lv$nH8+7x~_HOp+ac~N@oN;|wRk*;m--1Nc*D69hhN!uRBk2iza6x(;3m6@l0mgW?`R"
        b"Q5f!kl7hxo4b9TeJjMl)dtUed<IrXElJg?;V=^D1@tPm8=Cf$*!(hJKFW%Tsllu{jKB=@3CrWZ85T>=y+#p{g!p%D=hu^&S`8LC}`@g`"
        b"|&4@1d*8m%{tk>JI~+nzWu~cA9fjj{@R{h-#A$L-}|m4v0nGrzAMJ_@b3P#?doDzY;Br+nw%zC8F{;MgX28QJ%#wqI}Z=9TAoZfInNWU"
        b"Gq~V4DUPK3z^(;(fy;+=D){s}>T%RtRchiI?+a)zIx>j5{A{l(uy(w|r$L9Nrf+FqKOIH9j8P`6?q7`n#BYgDFK?{qX5>zk<y1E1G0Bt"
        b"TDL^t}Iv+bcl}b^}K%%1z1xRC>9+$*t&Bjnoa&RI1r9HhWByzDcRxpQmuyu*%P!!Dx%P5k?4ON5uFCP1zD20}=2tvm~fa4lVXn3ma2|^"
        b"zYu0H=xn*IHXH+*frJ-&Vv&@hNXC%scG(4tj*N5{}Q%B6(cr*v!W4TBrUF!$oz>SR6ms7((&DI3_l1ud+2W<`gPx`|R|>rG<zso}1F>*"
        b"KO`{vaV|m^71g?JcPt&-&1E9}$06{%NVpxS!l-lWb$ISU-gWxsmUSGkrC$$9}A6e)IX&^X_v%&*~C;*xd$6qmC@~8k;y<?sAh)rp00?+"
        b"uVxHvocrCgU4}lYUR0xcbW@_Y`h8VIz^U?;bc5Q0jA}>RijVtN0LY>>o6hn%U|2hj(3Fo#3<BsPb%>%=<fJ)q>3@RFSv?^t}VU))mBjT"
        b"V?$bVggxP9Cjb!Z8yKCWIuxBb)zMWu$sZa<1MS^46N2fPK^8{eMusY8$AvmW^#HrEbiS1$pVPvOV<Ou^ReuSm$pvr8)yPa#rFC&s>~t6"
        b"RA-Or&GGC^;*=(^(Re7`wk7GoV<o6c!LJ+*ftn_kRLVkeI6Q3QG90@Lr0LI$u2L?OF8>V3ssG&{(ZpxWN&y>-L=3Iq4dA8g*g|Xx@NS+"
        b"kP>YUY8k<V|8@}@GolGY5-Hf2GjZ)G<PENEJHzKo3N9^Oj~(a-w}(^c{f#7^w;u@Jle0u=h#5z)^gkDjyz7B(|v2~UdR>eL51<aXH6lI"
        b"Q{0v;X=A$N3A|b1|aIZ)2<;I8ThoL#Gf_N#Lm7ZrF%KnXgVoMx&a$5+gwi^Dq0PqZ+6!t$-C%wMdExX-Q~!ksa{M9&7u9*7VrIv0-~@X"
        b"tgk$xb*x<Yy6}7t+_1UW=5PvR}?nzonxCR7nIaIT^@f1u)8@@8JEnG^YjMEFhyb1xkj8_;wCE7gmq7o9NN{DQ4xlQ^OzZpYec}ltU>SX"
        b"jv<7V-gUgCXTNiaj$E8U?Wj*HPR0w1iUk|K11q7RD%iW7d6v<z&@nr7oK;?;y1LAs$WP~Qg8YZow&tzCdFkt;wEB5~g5yxhTrs<wCK0J"
        b"vysn2gL@8|Qu?&xp8Z~oPvq0ACWa3AwOhnr(M(c9$k#a(xpD|WqoVUA6XVAJ%gfB4FtmrRZuBJoA7Y!cpf;R|&^p&WNm8D5&OVM<4&A{"
        b"qVb`oqNCo!d>FrlG6H><UFFf|Gu9|<UE1U%2&(>z^0QYCL01uQkazG73+jJ0;GRpu}0^KKzCjTyGtKwV+!c-yu#tAEpT@_OD7<i@4XL3"
        b"ir2C)!Wr3nUxI1046w(!#6VSQu3a3e%r8q$Nyt+=k<h^4G7~;=$!T*W&p*3iug3G*K0UxO<9<(4|fRO~Zojax9B1Y*gYZL=<+8s%)VWF"
        b"V4lNsT@f1A{>#oM9|DjQtUJ?`XLUMVZnT4s<zo7-Hl%9;Uz}eP@tE41v_17Rn8cwF0k4n3pv}5Na!7TVP!UCr;{ERp2wb6ySCRt^#`SM"
        b"t$sN_{K@m%i}**QeGjn!XqiNzTldiHqV=9GjhMCdfHk~^?(IeiyW)J)>D$RMHj&FJFE*r{v)p%(UB3f+2{$1qr^$Km)iUn-TX4!xNqbi"
        b"TB<_QXk^jbQr=GwBQK>&C%6XkXu3hgxppK7!Rs{?2^k0-;(@^((3vKcEWlRM0?;RtGgm2s5>~3kJK}K#ea>{*JlbnLlSNOSQ-ke>W*;5"
        b"&yDtNhjkRAAT@)ZIfw9uyW!29l`k;|0p3p7lOT-qY!TMwd!6F>F<sW&<jDAM&|H2OX2)48Z%`LGI_X1i@>M!fuWGhrsC_cKwO{o<F9-^"
        b"PA!c;`GSyh{hVnBBvoCYG3t)d(eQEkcc>EFz^kj$px#uc8*Jf<=0ngBz%xCoJ)cvuMgKgHxWJxy;-2*OWAG+ol*jpm>)tW99YXoMI=Tb"
        b"fb3Uzz1$QqQ^~I-K5ptL{oTU<?gHL^t0LHh*9V|WWVmbV90x#6xLcXLBs%!-K=sly9rxC;pB+RDsj0~Zn6Y|(B;ALDKsrlniQqifH4pE"
        b"O>jD*VQ71g%rFw!mH4tC&84ma#SAyEETcprt0bcw+PfI>!abT^m=ODzsj6NRhGw_y?KV7FBAWI+&lMSc;c*M4MUU3Q#^RNX8o_r@53*W"
        b";VXsavV(of-262~m&o9|Avaj9UO`83H^u~0xP5#VrVGkN_gB3FM7xSg?(-s9+{s))oth_t?Dp+ECl>d2Q$yNPchR?xJHxd8jk>K|~9y#"
        b"*(%YUb%As>EISkM1OBq0A&nUYKcZ{(xi`~>^oBgg-+Ppzc>*HF^0fS0KwiuA*~9+KFnHK2`>J^xOZ`<jK(2+ISeed*2iRd=K7Gh0x>2p"
        b"*`-w`Dn(Uu5*Atxx1i{vS?G?%~p1CmizCq8hsR_@^9;*i8PtgOWD|c5wfBe}r285tfqlckAE>W&8PWNSxwd`5O(1{~1LEK_}m&{&Z{yr"
        b"UnO;{K?j#e$|{{euCboUa-x!2?OKpjF#R-t0w55*%Eb(H8br?K1+SiwssS!>pT(@MjMuEy*rMLVe_%>kXAMgCtgTUcv#Lz&C2e2xyN~O"
        b"kZXdlp!&=6JgOoej3!BMaMj5bpgrE|+G(kK-<5KeRA4*<#@ohff&S6y8dGsyUrSN7!e}08^=6jzHdht;>N5;-4-ZMO6lC?ZZ@w-~--^@"
        b"w-Li&`4MhF`7oSFp&$h;%9KYJ0fVy;H>zx7VU|wbF<P7Qv7sE-gg;K*oH>b|)wVh{L*wfj=soazyqNE}^7=pb*vlAocp8z8CFiF?N5@X"
        b"6Fje2%>xl5a4kTzAgIb>(<x+d9JDf3|S*0_`nh$H35<VEDG<x!hBVN&WLlebDejt1L(*XFGPB%GMW5GYRYkuOyTS23u>5!%WPETnVWzg"
        b"P%LKebf7i={X4Z>I?_E+Za??!Q&OAMHt4h62MPmbgnNVe7k_+y*Jx<Kkc&D>jW@*#@N?$K9%Q`b?+V+><hS&NiO9j^LeP@-%SAx2Eszo"
        b"^XszNmiWGnEApr@Cf=%sygYR>$`y2Nmb1Sx1T;oO}~xqIZ9(B3Pw?1R`)=c!N?fZJ8NMz@gp?-=Ide$0Q8KHj`g<CM&@RkXD4_7!8T7_"
        b"P}WUPTDkbe;L<XsR%KBHV4SIy-9225eV+_f!~4vB`40PFwHkDOfd%s~`%4|&K2!F#Ms{`xVO3qNC6?R|ylF}hyv=fYx4Mk2r#bObZPML"
        b"Q@ilTdB6I!SVB^P6;hV2LZ9-s}Bzkyu8DdSR0Ik;27ds><72m!vq+?YC8``C8<$U?nk|WSHsIT8@E8`T{=49Re<;iVl{^kJ2PzOJ>`na"
        b"vLX?f)IosE@=BY8%nEA^n?2=iKMb2Hax&UmpcDf=;$@wnZl<5k6Z<*B<by6|;Y4%8HyTr=|j5$h_Ru4|tx83Hnk>dmDcQ!`m~ONQyccR"
        b";<fd@Cc~6IX5Y{j~x*M@;CmHM<2>8wLLLFlKlx7;e~1M5m4Q64vIQDM=9lA@b05u$8ZP`acVxk)uZ#{lb1Q6|d@f@xyl4DnfK|eEtNWG"
        b"dcxA=8#IH<_`{Ql=B@6Q{n+u`=V`5>kmw#B*gwUt3BvLvu8;Sx{b{VX+^8IZ^=^c=vv>J;pofv4>03}GEc$s+IF3}#o4=e*j)xR8n~w?"
        b"8Tn)BnU(TY_in8Tp4Qy6LtZ&<n$A1Qa`B1~XXkOo)X`W#!W4-aMxovy)d@U4uZb=rY2Ey-ZU4@&d59=?X*N;2tn;&}z=fp~J=oQ-;XG9"
        b"<*n5|am^W`>lhEM1Zg_{aseZj|;KYF~FTGb?arUR*lR;m=UniD+tiWYM>e|<iZ8;_OyZ%b$=j#ty2Ndp4Kw<)Z`PcE^{$CAZ*ch4)Cyn"
        b"PQFlCI1uH0#eJf%EYKiQba1a#f0hNz1CsTo;x)9_-Nae<r^qqP^jtej2fo3N3rkXWBr>X>h*fI}1gb%hxk#6aBKWAh7v69;_~Hp*UE_C"
        b"y3EAlp;wYJ&RFch5(@U)orAhl{Q8D!|9;GD!9wYOdetZ8XUO`((~d)2^pHXg-kNQm`2Ab;TF`PTA6-<<6a>z<s6aD#f3#cz-^0{M$#%_"
        b"txPbMfhZdYx?h6S|0e*A0*}_dgS;`(#pS5eu4?NZ2v$K^9d**N|X3sPR8#aQ+q&fPk#RA#p=IDLItDI{};eCN*=uLHwmSB15p<c_{`ot"
        b"dgrjrquoUZ_jmY~YgWe)O5Ww()*M_dUEaW^NNnq;_U?v3I0m}qQZ!zu4{tw~eOUfH$sw16>TSQZftxBy2R6^0koVJf*{Y+;FTdvevhq7"
        b"+f{U#y$(>JZP56(q4Mf&EM^gViz(5h1q)v1hA5%WuCCE`%GzxROSsE2Q*<J~0%2O_iv}AUQV<9RDk-vgXUDk=6a}-WAcxkl&8JRZ!5~q"
        b"(z+;i<q)~MXskX<?mb`UH~uZn%q5#fGpz}wbC&!?mp2@Qud-jg%vPR2~!P|;;}SfIN7`J?cs-vRT@W4$xL%6Q*`t)^vmZgsJBV!6NesK"
        b"{zxQy#a~RZkuc6yGgntUFFDg{u1Ys{4|u+v&lB%+W8wf{jyW`kT0hQnjLE#QZf2dGndyGqj)f`uDTVw}E^YA@)ZoDlA*WlhZo?h(~<7H"
        b"vJYO*rT7nOMSKV(|_RI{yY#MXdR@hhlJHF49!4$TSpDEs<ydME9&Rl>pF{&1;xX<bb@%w(N|wWT+hhQOhc$xYx-E{Bz{%0p)764>Lul+"
        b"#=Sl{j;TClFS-m9E1RKnI4Lw6b+!<{+?CRk8+{*k^yXCsXDP(J^>%jLcs`GP0s|e&&<VkJ$-r1&KQP)mK0PvH?rBp@n0S^}&n(R-Z*aG"
        b"Gxz@?G`Z?-1;(0UNw_eAwP3@Jz1}ILYenq;wL8$fbL%?k4{9w)r-?6L%k#|&*&4c5bKvH`t{xp}BoH&%duykP;Y->?R3EgV(VMqB^$$9"
        b"lzN?v4E5I2mz{5D*Xo2EyNW`HL1jJbOZ7B6>ZUCJSh_pZ5oRBN+-W0rj&q15!PPVBch{hQU_HkWGWSm)&8y_J4(YsuLpZmTrls5>f}zt"
        b"C1emBX1g-MgpDZP@MOtipkM(RFa@(w>oxge}}^R0SaB{p+2RuBN4{hW2<Npb;{hY5`sAP_6S_Lqxkyxz@RHJT>S>FRto4j^<7<sLk8S0"
        b"ndtP;SgTNY@fYpD1QL;Td;|b;^F>-W$!%XI;X83Oq%&{4?X*2WNk~ve**0<UG;U@-usf0>l$-QTi*bme@v`6&;FThlI~sZbO+y!{g%+w"
        b"YyAo^g$&Wd@fsDMC|(#^?9?jfho=G(7J9HFXt$B(bSVEMdsEuA)V?)P;b^e>W;gVh@(IpC_x7@^t^Uy4*l%&J7nIHH8}i4wr{tZCqm?F"
        b"4-J1NY6>d)N+jCU{X_<K^#<9Xw-US64r-0RF#UgrhTVh_P6paAmW3$S+3DxN0jMLudT2MQH^{tJ`{*kuLUibX=n&#|$`f{Lks{Ml3Q@g"
        b"Y3xjMDsYg)7)-hXOV40e1Z@aw8+Roq=9?t10Kizq7o{LZTTt+MmiKZfe%zZVt=@=K^U*u5{D<Gf|x+lq`oEt$U%^$q_?|5tixnk@H!0X"
        b"ATH-a50gaJXcdT|HVn7`qKlkDKR?`_}FhH~aR{&l7?E5#@>LzE{5f<+}CLUdyE8w}Bo%ukB6E=~tD^__6tF<M-NMX}eQ(gU)~F`q~L^f"
        b"2=+${^NsMTK~(XVUzkFMO7vL*unFMT%3-7{#5FH_h-X7vhaVs|2b2#1#mfX8INr=D5N7S6GiWKO-n|p!ydC!x3&u4#pE%X7q?DuSXP+("
        b"+P#_Xs%lZs_=c}}8GB&gwbm4$F-|pIvqdFM!qUydmR|qT&cu1`$)XLJS$KV=rb9_{jTu=-TY?KjptYbbyKnMl9+tkHAG~`#bWFr30j5D"
        b"DVTgx)QoWFFA{u38uU{9~Wsw9!n4rb8w<F*0)LwP58~KCij->-@#kTwU@<yR4|JdDx;!ITzv>z_tmTlQCTn(Q-e}Lys=cutT@~;Reggb"
        b"fEcDDk~>#slG{4)RE`CIAlpkI;!oGJxLNy^Xu_v8D-Ro>rlz~IyXe@LKGw@&tJgvvJiB7LI0PwQ9^&8;ktGdi3ty}H%;rTSU%{$A%8v$"
        b"?^w7Stcuc6(+d7w2_lL;`Abc-;*@tPPa!7_66PG(ehjf0u`b<&*FmxknWvH69jZ`^tZ6v=l(!+$K|}!Ln4$`wuCV$D3W(IDn}aiHAKpi"
        b"Gd`P8r|M4mbOb^@?o}Ro368NhKAkf-!b#gH!9?(PCEHb6Gz>-TUj0;URX}nr``_TD;yoUSPHuA3mlQdRqb5{QSb7s$9HRxudu<%>GscH"
        b"I}X`EO-a7m|26;p5>E;J(RO>3n)C^@n)qAW000b2#4M??%OEqcyZyc<vpnD>bFh266^)kQj$;3t%95v2fBjJItOvPe)7$tQ>J37~(_!-"
        b"5pWu+?L*_@@huaGR@X+<rgrBz_FvW;A>4>zF`r94D1)Kl%%P;RA8sC}osOZF=-_uZn<IQ`}XymGf_%-G~7U)2CBa_@zK8&qkQF6*ECvm"
        b"xK>QpiWk%xz;aQHG>Qj{E=kHn-B1l(wtMuF~$R6hXBE^XQaz-$&y^FmNoosHBBjd<}FxU8NJ1+qmg`Vq#H1{ZPRd4@Z#FWmB|s5C6T=D"
        b"VjJ)r=vlRZL&}zJ4_Dtke0!E1-!=k#ftijWnK&{B69|gBg)`e`A^J;K{wCXoVh;M@Rv8CBgcl#yIwAl;HvHvK@)dpy)^vwEyM!su3t?N"
        b"OP`KNn%*b2@x&XA!{#)r2~&A#ObC&SM0&eVSV*}==yMY{L*u6Yu1xTM<tyZgK?sw#qYu<uVmz53QIs0vhmDW8lNDV;}~apnyZ!K8q*Zl"
        b"u-MWI)T+!9JCwIDsrR(j^;y)@Fo!h9J2Ic^p6J#w0`=B5oD;6;PxdKNWO<O(;Aof2M)#+UW3@{SW$go1`BBmGq*8Et3~6YrDHa(LN*pX"
        b"l6?A080j!6MXX~U|j!54vbJ#Upve4j^FE3)3)Jz`5)r2#y2pA6$u&|A+M0BaBBlw5L)kLofZ1G72$J6sig+&DAS|e@GGg^IO9@_LD5{o"
        b"mZE`W0zCTo8^qxsZZGuM+{F?LyE**F;Vb)KOouR$}ftyl5o>9w=}gKz&Ic-!_Dz7@6y#u@d!iyCX|1HSDLZ8eNBTfPBYZO=A*vlBpxkL"
        b"pItnwN(iJKl|2vo1I1_>hJs=1oh=FJO=n!pd$<{<_n{Iyo>U>r<eY=NK@xf}}{579`z(_EvfL>eDrsd%ra8>i;iUi4{UhnEOUnn*DFGl"
        b"JbAZN)}@L6SMV^z*hekSxFU_5oThR6g{1P_G*Uj9jN)C)AQQ*{om>`{cT1-ss?&nn)_O7Yj|yS{UgOilKS?N>d^sdW=5e{*HGG#H73&z"
        b"R=w88r9)BK1sX?Zyxcx+7<z?_b%rg%(m?2he4@g*9KNKUaM7QI5`y3ucu(RA;%O>oA;L86COzNI+fhxfLXtulTllibAD(b&(ShB@$`{|"
        b"K%zMm_fF5oyuSGJ_CvC0MjXu=Retm6;L#{0zGc>f<43s+UMOg}C<}zyB)d3yURA;YbEIs_$#lqL|XxPrgYA0wYE}?37Tb&*>dw@0gD-1"
        b"ZiU}5rjkC@mTCZ@+moOqA6EbB;B+6*nQ|Cb0cr*Z1^B7Z)TL=c4neJvx+{jH-lvg)?6+5vfSk)f`ATv0M;%*?2Fl}>l)Crnv|L+;m3Xj"
        b"}te&hA`IpY+7jbp>lHuO6_TC2S_P%IioVPVJ?whxalF+WlQH5}ug<Y}x8V&xUS9JdGjo?WYGl&r|VICL{?_c6PGkkJN11e!%dS@&Fl`!"
        b"!~xyr7W(=AQ|>3x_CIf*zGklH>OEgoohtoTc>PVsu)K=6VXZ4u2mzqg#N?PV=Mitpm4^~xJoNRXgUwJPXzct{^j*pv27^*O~#5nt!BS+"
        b"7SmIrzQ`k-?sR0{@PqfMwQtAgOJfI@_u>|_&ObmaQ~*h&!*uDpwT<QOVYH{oRbeP2YjPy4O|jRwRSDU^N}a-7IGd8J7My~8%x%*dLY9}"
        b"beu7JJaA14}k(wB_<5!)V??L%;<eTHv$hA9ECq9}BwbLV}b}wjwgqN1L1!<p^4T|ie+p3r^FFtjw5<*IO&o3AE!T~pvs1<6qJ;OQ|Nrc"
        b"|<c5Ug!tV>L}bJus(-6%0!us>F8?p^zHn#hh%WztIH2hRC#xf|-6eaPnk7LK6&p8Q^BvgiHERh|7WupotT`(-`p;147&m{0xBUtsT)QJ"
        b"wNs^MCLb`H83WuXq3FpV6Sh$f~u1f1>bdOC10~#-la&RF9bDEs7dT?<l?~V5+KZowgSDjRpM~#=^ZiTS*(R<U{snj_>Xlq{kVqO6zy#m"
        b")o;u4${1r0~4>WW1(UBD;L=f3x^-{+wmQ<H!<%AUrnZZK5|1ru%lIJ0^%L&>FxPq-p}Ekx{y!Qxvl7*aL<N*nM#=)ngGTpjngw@QwEd5"
        b"F*`Uqz}MTI=1w_1FxO8U=@2j$T{?fzLRyodm6*QvMka5;x8&|Z30Jl2W!9!GxKz~(Ype7&3@^{GY;e0hh)vD52n)6CNWe&SPisAh#VIA"
        b"@#8ug}x|R}l7C_@tIT8X}Ou_4<)gqP_rzclAgqlLxu+xr3b{h(oi`0Te=87DV-sD=!@5(4PrtPQ}_(4YH?rLUUBTo^#?M{s&%_~a+rkL"
        b"ZYt=G8~^u3gmwUHW3Pjl8$XxMbL$42zeZI(`km@f`r<<us}50&qqwnUAtp94+Z!{t~q>)ZAirHn18#OGol$y5$p_^q(bC4p&CXs!sBub"
        b"f4uHb*B$+N?bw)Jri>Rgh+>ih<5|wS+_@yzoiXz5eXSUS>mj;YjQPsXEkL8fbkI{yd)XXhV|`w=P{Q>I=)-{H~tw84VI^o|<M#+P1!b_"
        b"E2BNItp1*uE%;Cscb_9&L`#2%5ru+m`c3g$j$B9gUEK0;qGe$Auqt&H=%pCQ<ARaH{hsl7&71WxjFUnAUM)@YmV+hZ6$t+RD1zxUlvrQ"
        b"iJ;DpEr&6zKkk+;M*F{7NDu$z@0!gQ4S!}&rxywz$5s#DAN}S4loOK!i*u^+{;7po`^uQQubn@?ygK7JXdBh^F4-FP*93<^tMh7bq+Z("
        b"-+_MfHtzWiWPYdC7u6I0`j<y@<xS(5(Z#LdGzpqt5L~d{n^h+mq=N#py>OpT9w<qQg=*_avHMw8qgwiCBI60Acww?X+y|0{uG5j^c{x-"
        b"qZc8Lvp#vO^<&%W-~G>HPH{hRG8DcSXzgB3Cx)xm>`Tl3`?hHUFoIRz(h{=uyz9o{W{Raxj|n2V3Of9A+HiNB-qR6YXk_~-o*5B1}69^"
        b"~&sR@et+=lO5{N>*&7fd8`rNtk-`6YV(P4*kdfUP&7H|FEQ7nx=0oDJKi7-e|1+#*$hm<2EbUh;r4*+QYMxC&lO5k15F098Nywi0`{A+"
        b"g6%Z&j_-r)RbFl@?ya~7jm<c=BNL~k%G@vzgcN6lt;&Wq(!ACeMT?r@-6~IaO~Ub50=THpAWti!D?oKzVV6PvDvwn(V3q4<^?5S8(FL)"
        b"(3X~KRo3a1AP;Y!tl6W&_AStWS}}F7%U$iS#yKuZL6l3sc}LFA245X&2F^KaRVCQgH{>jc)0eRQ)|7ZA6I{m+zB{_tvWt;zIqR88O<Ug"
        b"6PsZ2X;jYgScT!>UtD%pqb^uN1Pch2X0u_cR)G!<E6*-F}ZJ9{vsB9X}U0F`<T7c-BV#I15mX$KM58vxvN{Vvn*XAGkP02wjjvYOFu}h"
        b"vj9}2qHBVmb#mxl#uRW|8m3<y8iIl&1zyWc_0Y}`?fJQ2_rfvfaF<G22^<4velmQ5IF_-mXoB&=q%4797;m>pF$&9#LhO+Vk>SyzNC7%"
        b"nEHYp2AHzQu3jjQk9QDl?6>HmQqs;w8$B(uUqF((1Qy#<yX{!ij4_zY;pPiIW~fvr+SB%ke2)J-N|gN3SZDLO5^!nr0Ym=h!EQ_b|}6a"
        b"Yphxpl5D;v}J6OHlplpo|&Ck0C@KKRRUF2XPcf}S>~=e@JEzdwRK5xc(4vT=1e(pw>5oa4HO=<?DxxWPOdlZ*nCj63yl3#+8x+4YX`Eg"
        b"WTzkRKWsu+pA)NEO9V~sgsffvFPEmSoWb`xX?)U~wzHqV{Ipe!j2H%*$n5g&MphZ7D`!|z0Y^i`BxbTU7Y42rp^`K@A|oXVo96_%pov0"
        b"tgF6y|b96>?=#<o#*$Eq^`g}ozYID8bj(_3dQjr}oYa!C1ctcuN_~Vk3=cmeoMgDQ!7Gd=fkLHybUx&V`ifzw)a`bF4z4*Jk9~S2B0cn"
        b"$g%zk)wyp7!~-LMDKRVMc3>{OtcZn&1T4H4}oU;1-lC>H~~r6E>c8Iyz;d)Sny4^R`RAuq7$q;nEG&($BVagl=e2+F=JyVM+=no!T(_~"
        b"qr9V<;j&*zr#FiTW%4=Ecu)J~Au*pu`dr5`Ma#R>yn$kH>(ok=<?B^OtkTO<toku#YuyD`b?L-5gKwpiF*iuEg=E*SY#HJIQXy;nJM~V"
        b"bS5g=1Jfqw9i*5tUtFg;-mYdsO2BQ$o%2yE|=CyK&Srw(<tnZp37*_zuu6xj(=iCt|b2BC8_{O16A2H&Y1uD{bTb#$1b2mVF)l<-_|$M"
        b"-wrg4O~b}#Py-znxH)Hb0&P{44R-o+y{0)^@?<&2pEpF@l&3&8JoCyxg>fpsF={K7o<urYk3N(w1l_9bf=X~2zsYd?GBSqImAG_yu(-A"
        b"p!n;rxO4D5@h*$v#`{L@cJ~X0^*}c5GpKyL>KV5wS3{3K;1_dgOdO|B~bJ`t4%Jy-cOSHbWxY|EQ?-+CIH|qPuE5}C*hn=%6j0Vr9q4i"
        b"|6clkhado$mBT}DLBFyRj=T~}_r+wU1!B3ylxez4`fuYJJOIi&5g3cz<i3;{z;pYr!E@j)8zU5(88Q_7FYnDff7JHYV&h-NoQ$wobv^O"
        b"tb12`8iI{FPkKu6rjp$6SUF$Pv`NZ7nZv3j)VnUb#||gBAjEUqQ<kT`<At*CVOuB+cfBC0NzR1M6S9y*JM3p2W2GLdK_equ+#k&kmOht"
        b"JS~U+BVW#etiiI`Am!eVtW%5lgg<D6@QLCzo=dkFlK}HWt)byD`f6;1y+cTnLVww5p#wf7Ikl*uI@KE{lNJ|xvs3jGIU!>W{FR*2Wwk5"
        b"7p`$1qI3E#cTk^`M=`&{u@8^)uP@gn$j!I+9quvj`vS!PD#ehBr<y)ianhuPqv`Vgm{>rAVUPq)X1TVjQK;5+i(E|=!|3%KN15J@trU}"
        b"08@a5tV@R^ygD~JW^CXlLxH5%(w0fHq<=sLqg7b}d{%NX|dKV3wJG|jctwes@PAu@9RlQ6z5$+d2#27jaCHoX|eE|J1IlFVtEliJCe&K"
        b"&p{Znj0=g?zdqQ7r)pmnaLZE#9i<EU<L9;#LGo%X7t!p)94`bP1h+EsuQY-Oyc*DrLI<X@aK+?i>bZNl0-LU?u=*AQEpN}SDF9slsL_c"
        b"V{`*?AqK#b3R*iJ)PXpHSH+q0yw7_>_0Mzj?=2u6u@mf29k_{fzq+2C||P#DBa6#`|W*dMAKU%WO}}<g|Ij+U%X9P4$};o;re$XB${o)"
        b">4gbIe*QM-x!3=*Kk|+RZthju-Ycu+zSYB)k6mh5DvKX)VZS8x06A;(yhbbNqrUl3@a>2%2`ZiCuT2SI(FbXO~-L}LxN=cDEH!giIE~I"
        b"D@H~F-^AW(hH57}T085Ci|A9;z{A_#l3AF+;8)F*He``Z&FQb>3YdafBNA%PMh(Pw#in^*c?e<o!*fDQzZ(QgKqGwN-QzK#sT<GMH}O{"
        b"GQ&t{0u@5ftN4PL!mCv`x(IF{Mj;0TjAhsVO1K*da)^c&jz3kB!PCz8o>%<;|TcUM&hmBjCQVnavx9v2Ykxymp6ZQHIrQ3flaG2lR<FH"
        b"MfJNYqn_kyolYYe=_Grw5MG4{_DUAL9APu$C+vb}eTDFWkbP`Qdmz)3m3T7Oy0y?X!grl)xy^&{kG-eKP4G;--T`rHbP2+sf0mi!06^c"
        b"y7x(LTc$5SqkNJ<+?T6C4C@>E=$^uxD3$gFd|DFMVZo3|Ua}9e3BY=Kjmkk5jN^HtFx*KA>2)uUv2i^fN~NrtzoaKg<3x$yp(T%In+y>"
        b"k_<G+VrWyIbi!^8lw97ZT7!cp8P9^!kzd(R<Rd#A2&;KTN4uiGMmC_qGGufB3yYTjVI2{LE!V|ddfy5%9Lazq%of$P3^Ugs^FMzOH{Ni"
        b">7j{i2FuiaF<oO`-#pp_i+owgO0Nz{^tZ%n%yQ5IX}v#mJg|XU%P4vg5mz((80vnqna~=hT~q{3+4}=ei4%KU2My03t%eJ~112X_$^nO"
        b"cTs_x6wK(fsTi1;B@!J<xH(WEvCvDo%-a*02{N~Z=P=gz2y}Q?q)b}hO+Jt9Y^xKX%EuQH*_~$QrUMGxpuyk|&*1FC3B>LK1>s6ppkYB"
        b";S<v<O@eeQLzjQZ~51qfsLafkU!x%l@QA3>g5npBYtFhoN7!|e+^TDL*NACkB_)m|raYjestxX~dUcBoL>>%P;oNfYU$eV~CTv$NKeJI"
        b"CnrE<f~s;tdRQXNI>m)|d5{uPz>yvgO@#7q`1_15IF1#pm%a*`FYmx}4U^l9j`Sz8f;<ayCn`_wFM$F*o=%VGQw0642K_Iic*G8=o4OR"
        b"gKLr@OuVZW^9Y<(cqGxxs^6#wFlaOWlbGnXLm$cOZ8jmD~|T<y=g7}^bA(R6V*d~t6LQFzO#dIa<0%d;HqzKAzW~&xXil=KUgyzU${Wz"
        b"&K#8dnt7+M%1tiEmLzfBzDtyB<Yjw~j6hp&dtW`bzk}BR7Y~e}I?E)vuu;{Z6kVP}%u|oaL@7g-iewEYUr9=}LgeGx%7SQml(W%hPD|>"
        b"FaVd0j6Z3^&L^|VTNRuPd?T<BeC+b6|0}H~*)}jp0EHVzneDU}RHs}kBurJqf$i}BD2?A)#%%h&?+1~?w%`IcSg#Mn<aRq*$W<*Y#)=%"
        b"K7WxPRMseuYCPPSHIOQcXOcVWobW~a=6AwJ|(ag#<e58|{tye2=LoHUzUyOLOhP}{Qk;zkeK8A#|bFQ=^5bw@Jhq6)1Wsw`MUrCSs)Si"
        b"-P!g09rH=+5wUOMMso#U{|!*WO>x8|WBmfJ+8PAFP+=!p77?vcIg?jLXF-bZbSj7L%_crP?5h3EhMBj3`&*yyctq?rFVpa^aix%m?e8k"
        b")A-TxjWGi3IrELQ$-oA-Z^AkFKGCi`Ahz=2**ktmuz~vnjnO>%ziT;=ooAt80#NxYmkogNm}dGaGtnVRo4P5lZm)iCAdcesfAjab3np5"
        b"j?0#0rX?nq)?_;g+F3z@DVOaIL^`NZ^Cejk)hY3Q`OHHB(%D(zsJ!3{k8fp&(wX_P`1SZgbk%dktL5@koc<YlY4wqpp1<~ZBIJj~X`mB"
        b"@CYE8!NjU=*jk#U$<UvSfUQ-Hps5>f&mybxrMuX`B@<`;%f;42JFour{VT^)iXDI0}M1`=}h{si-K*AjU$rw}I0L_Rq6lHgWQJ))?kM!"
        b"Zy-#s-=#}mG<mz0h#sM?2rcs9TIw=6U5mG0l{uN8GA?zT*q2S5`a&aP<8>8dQtZAu>MhS2j6DOh+?6q%6^PDMuJMk8M)!kCn_f|#)?Pz"
        b"e4-glIVZ@q_nb3&*Lb&}wmK_7lSMnMdKXaT#-Az(i34>$~_;$x~WKjWX-|!DfT;*$?_xf2*G~NvGK*?XUk$)iYpT$Q)UmuhZF!fo=?%)"
        b"kSVZv4@2eQbUtSz+ui2sbW61UOCHUm^x|jGS!S^%522d@#uC~c~6HLuo$G1jzxU!$WR5;+uNRJ)#q!boeQ!FpQo~PbdXS!TM)GAT=SWI"
        b"ZCXW^-z^`{$PO%(j13@i3agtFlhQ%U3H`~f@hK3Xy}qxbp&y1C=!EC+&}D<f+>vB)IVNvtl$0WYh$`}<RE=Y)N_vvCD_UJpnFcnGzmzp"
        b"SG?NxhV)tB#wJ;qKE1z&^Utk}DLYWaJr;Yq1A!9bK$fXF=A=~OE=O6i=+o4at!(|VL``t$2_wfPBOl>Rohtj`2^8#JW;U*G8*eIe4Fhs"
        b"QmA?B-w(47mFi(2JW;ov+<Qqd6z7TAmCbdxsLfWJJwAtPVf&fZ+wa-_{#Cw%(M{<4j@y!zNwPTThKfvnpy<2`i7jIY1WHNgA!!&0*9Lb"
        b"=f%GnTxw2AsC89LZnpjfJ?*;&YNudSTywSFOKwd_d7QIx#({m$#1qlZLt>-J-0wW5!rNW#{$K7qoC+v(z-(+2G*A%4mKrVcyHotmNe7n"
        b"jy})S_vvZEEiB$@%bJbXPKE&ldN`GQiB`Hv<mc^7)mM-Qa0VVC2KmkdOeywoTQ41Dc!0pjKzpR86)U&Oio2(S#D)Aq=`t%OMxSjqQKa$"
        b")coj3Wa8jU7^oYU7Bf^367ixc0s44^ha$(O<LTL<orO<EpNBuH7E2o9zblOk>yTzJo>B-|V@1z?_<rEk-()rQ>ev5P($3V3_fs>Q<=VP"
        b"p8-N<>oS+lYliyNpijgzjSi$egWdiVI(>G><V5WOG#c2M<OTebOU9&<9nH3H87{1XGUgB2fVyuaxRj-r64gtXm)7PqEUqt9_%EvqSP~W"
        b"mRVRxO%X?Wu3$bc5b?Nx^jW<P%vPI#(2+WyWzKfbh~I*xyUljV)rvYZMW29gU;uEe7$N#K+`Y7`97O+a-e(o!Qq(fKct&|y+ULUT-7Ps"
        b"59l>;e|^aaHL=I5GBlXncBa3xoaWNqu3~<aguMCC^?-<9-P1d`*{SJmvJY{!LYvIW<=Fy+o;&7uWooSTocy$K{V|``c<27SZfC6(GVl8"
        b"KCB#*-5}MFxo<^p0iGwr@ezCtu_Cx1jJXAuH%PzZME|yP`?W2Hg2p5DDr&>m|oY;g#{L{n`+l;j^SWWSVfklB%jv98L7do#STtx)8UH7"
        b"xr@}NorzA8q}|2QQQJ#pmq&T_24)O<S$p2d?HueF=x;}l_KmcmBye7@xS<s$EmNt%ToI(F9;$4~0a=BdB+FbPExEK#lWlG;Psnu%X4#R"
        b"pC})X@niWx-5-%e-v@`thfRUBwe(}<8r$o<ZJ}-V<^D5P+!#@kIJn}66umFruX$sybj?yEa<{HPyy)uIdz;ayUP2KuFv()LH!LP6zCkS"
        b"0ShsT0kmaO*AVs==~lL)(aNxMd}R&9%SiwEXP&_|WSEmMoZqV;N@W^2zz6dfLeOO=D53Ka9KFwnZNnOwu)*!QaslCq(YlX+oh%4y=c3P"
        b"96|3{p8}@-M-osc(Wu)7|{xWZ;|RksyU^V9h){t;T$0Dh{j{&PG$%PE%xo<7Hx670eZbp96`^AykfgIlb`3QbcU^V`u_uC6r+AR9eKI>"
        b"?gF0p*U{Q>h|-ku$o8V4Z-h9pT>7I?^wO6#Wl(I6Ip`*jlk(?=GKT?c(sz=Voja2b);HUqU|eEXD-&uO51d!{aN;mh1Wr7gIr(OK9;R="
        b"#0>=Em(u591{6r)e6`h4HJ(tg9JV<a8@}xa!;P-AMD+BE4f*UaVxn^=KlCY8xpDA(=qSdGhxk^LOzg7A-BbXBu>SDk80hJp7#pXJ_Dw2"
        b"h=VnG!Q;YKp1ZqDXu-Vnkyyc}8J_R?>Vs%UhS2g>4)dySwwuam~SY-*UId>I@+S<#DD~_<V3EAy$Gq3MJk6c4_CGzuY-CNij_B#;>(U|"
        b"SqE{1FzgH7#S^*Lwmn_RjKo^`K(&&o^uoB)s*7<w18QNXVlZW4A^s+0vH7FLZQ7tY(J#F{x|CL6a<M9I(c`>a|?#$r`52md;dO`Y9{*L"
        b"m&hanh1twFSf_Y`#iQpv_D=^!rQUYhk4_uxD?pCN`00Za#>3MjT3;a4z>4wt<u9kf+eq-6VPFp}Y1t5)E+46d8xtO_j>o`jIY)&Y-~3S"
        b"dP&qlGZ4;KY;JyrN%L$X3<q;3W}D2UJP!Fi5y=DsNJ0_=1shCyJV&m-FLu1%=?R1CsZ4roel!TBG^9!SI>efQT_CjBA;!2O}V@0orGo|"
        b"B_}mo`R&IwiKi8Fg$*e~0D5+cNH52b=J*U-qq3q)z?{zsHdU$?%7(jzxl7jMT?k?ktIi87v&f>9y@xnN=G)I#c5s?h@IIR&j=u0m7OYm"
        b"KIbbgn56<w~`<TmZ4u~oVd6Qn~v#cGycnC=66$*OyIHB{D5c*N~c4%^IhMP@$BF*>|2XuEek}zdVG`yV1faJhX;0bzXMbdckH;vrHp|K"
        b"8GWmIH}G`qAZA+LTkVo;)Le;G|yV_zV$;!{hMn((@jeDT0@Yug;f67o7T2KU(Z>QON=?U`Am<<-vi|4`tPn_5GkIH|+#Nqp>gf19sLcj"
        b"yWO3V(2l;HmzLYR)GMSXjmkWeO*pWg7r05<e%Znly6s3xsJ}b+OVUE?MMG%<J6EH9d5*LRAX3gCrgZ&*mB*B5D1#O_mm@L*1L4;+0EtQ"
        b"UgTi$e`7i);Okt)dgE~5m9~7vZVBw&H+s9Xk|#z%gE5gj(&JveMVaxFy7xfGuAiJ@(sK9Hvfg)y>mSTlVZxl^VQncY03fo19Gof<NLWA"
        b"^KJWsP^!vhfZ<lFW$k;Lr2)=?U}ynyno|dMu7D_d^=?%MR$8)kcv2r^XP*h_NsGzLj>O9y9h`jJnV>;RiW{1;j<zpy&zD$bDFB7dA+y9"
        b"1{IIB7i_=vLrA!UB%U<Qs3)F>-MOhP)w6yFjC{h{t3-n+*qA|Z%PR!WmuI#v!^J!B7W9HCSWgaG$7nfQ>-R(SDRoLeI$L`6P&DXi6tct"
        b"<I6m)3mNLaMbO4}oxY^=?m*K|x@987p#g*>zpXMmn5B8t7kItfW=G@w0FQ<rwf?_*&EjB<0py(`<^>u%IsvgsB4pk;q6r|hcJbs@iQB3"
        b"BN5P;)wR;gF?+sT=F&`A0136T+!@pG+Cd1GmF|QE?j%lWvz&KHJWqlN;}lzv4i@<vXT-PNYV)4W!m9|8c~-D_sGYIuUW$qa_K&dbGPs!"
        b"`hY@F<yg!;VXA-nYtUL{vGwj!{NL9oU*`Xr`g%GcYaBhRSv1%bFRLfJ{8>Gu$*0^un0%;2l+e7|4rO`wk5i)-GX~nt+J|&Wwwl%Q4s^d"
        b"1SY@)7!gG=OA;elz(>hJq7uzH=d6{}%3<gIp6+u_cYo^s84b1e+t<1JeCUt;2Yi^1bB;O2bKmzEU`SsR;)DE$AxvC?N6x}0&Noe{k8jf"
        b"JvSa6el!krZ*x`BjPcqo=?9k)zG=S4o**DRzXqIER2%Zu<&@zX#X3A82+<d_xX*FxbqPE2g3ai#2Gql!&gpB=VyT&}eUL?$}4m$+V<H*"
        b"xvmwVwCOOB0R?GdyXY)TZ>T=|DaFxp0Ad(L-(hfU{kK;!+QE+^@_ByzGg-T2C{!Y43fWUKvz+0YG44I8Cwz#v&P4Rub>E{K;pcFnAj8M"
        b"hw4L)lxN96h(xQJJo7o$PFXtQ~!^QY-4Zw-QiW45IT?dwF*tA8)I9=+4Pqg$heb-__@B&Yd{2>9=K9npcN!t0xr6N#ys%J!=hu{6xs{r"
        b";VGG@_G9k8c2N&d;Rg~gNItkX1d0E<hJ^GVz0v9F!6^+f1|Q*r<}mqyt1NmFLRttUXT8MuSY)@^}&)n{r)^@uhP}*HR&H%fA=vZag+y?"
        b"{PH&HXESvla|?@fpS6HKr4DModi1YFjPR%aara{}`~cheIp|H=-xo-x@W9`^9{pcSL?nTR-s(_QX@yR*ol&jaD#Cp&5w&gC6f%p?ykqn"
        b"`S(CM=ne*)hCFd;2*CBfO>_Emk@}f?RN{GLwc*p3$dv~D4<G9NfPX9-P>@^y(hKEYR!aF`Beu}kXy;JmWBGQ{fy)~jAj`}|5l+Jt|sO8"
        b"h0t!mHK6Ommy2cv4cP^EWI?zB~JG0%(a3$x1If=qGEMSJlXZ<F<EFw2&)h}<(=)|PN3@ru`!fm6uC26(9D(|*EI+|@k7_{KX(+b?a#eh"
        b"$0uIEj^mKCY)9T(f^%ej6GNpEG?yLoxWK#EHJUsSf~6pwp6s3v{=pl`qocT#KHgx4)<Udh(VG2fI#j+fDVgYJllEd56ZG+m_6$0*9og{"
        b"X_Ble(%XULat=oaZH!nAKzhX?IqH9%1?bif+0-^#n3V4el;%P(}nphd~4!oRC?VHw(P0cj>fRwzkn+LEPptGeFnP6CdP?999g|WKFU=#"
        b"%=gY&XUa!ZHeTcU+N!0mV%o0m+CcD!n~qnGDi6*5R3rd*Y-&yf2bkroTXyqJX2G?ob70E}Ii1oH?lOe?*!aS$rFSiF6NWmn-x#+C&+sn"
        b"rJxC{wdtX+xcZm~)K^I?>zI>*z!p~!YYC4%wSkuO@Evjl~W(o=v#dTQ}AuC>)Q6h)n=a31a4%Lt~E^Hp`o$*nxPKI|PRxCDlXskbU4fn"
        b"MJYguC#2OR8E*N3qoa6g(kDJP~i(x>z=a4)Uiq1{-LJiWN&VSKxe27{AFqDbCGEK_vZqpN4<slc3P>vzp;diH+3ZJubgE4F$YwkIw&%1"
        b"SMcokqf?vhS*#bN&v!o}05f?YwR>SG-sCf5=0<g#u^XpGK3{_HL3~A1j-)^M6+VGC(y=rMyWT`SG-b_qW@qPy4HwNYJl%n7gwj74r9gX"
        b"a<L+KSaEKY5Z&P$>+P@4*nNDz*ub4>6wS^3rjVkN$o7<=%CiHEM~dy3pLd%#^Z;&4vFw?zi8--t3Xhdd9td0Wx^wGzblq@e%{NVXR&|h"
        b"J8`G4*W$l7gG*Ed@~0cxpQjKI>TkPot=I(KzlI%e&VE>r{fi|%4E1p^`}$WRNeRdN2LSr#PFLvLAAuU(B&D5ISSwzv)^{+6>WXFymO3T"
        b"u%)_d-g<`y6Icu1jAw5DK#Jlft-XS~V{&B)c7kDb}?ja1}%0_*;1+AVCO=Rq=@Yuc4ZXh)Mv-UfGxX1}jWS~z!twp^4z4fNv{C!AF07f"
        b"(B*Yn%-ZrY!Hl7u;tF#4M_K-`HR(o3jp0$MstoE+|QmFn^gQ}yn$k?#C0r!i##C~wHs!nQ|yHd9X=$&03nooRUE%e2$6UQN#NM)Xb8(y"
        b"qviuvea?&m=Xyh`Al_>kuBPulHEc<@Mm8^VdiVI1*EL7i*I>Cq55(LlK~^`X`u&`xmcPRQCXrF)0;G$gC+5-E3$x87;u<ns9k#wS9<IV"
        b"_jd;PoEsOo*q#I?ApN%(%j<Np$;|k>f!Z$M;(6{U0t$y-ZF47zwqWxTP6GM%lDu0dAXgXypfBo{I|{f#kX!-KkkQ|Pa1hL;rHLlivCRf"
        b"HH8a>WnaD<-G=P_c#{N3DeNJ`RJ(*VY@8JX3(U3=y}NF5(bU11-svQd*6LhKqU~KX{cMJcu5q?%x5oCC@j}$;xrKJuC4&+io7Fj*lM>Q"
        b"??#0Tu;P$@MT9%zR*!`9$-^jNgCnc+ks}c_`%Wqa6AT6*I{=}QPcW_YZz<PbpkxlUt=pG*<_Dsm@WgJDr*E6r=&No{6)+$z~Z7ReHZ@s"
        b"C~+&_ABh=kkK8^Fi`|9Bab)tp(-HDJ2AhIkQR_-cPDgDSw@#uqNNBxDc1-7-2)-+)2dyEyh`Q6~Yn_geTa3@Rlph9{nF$KJa>(+r{Sb)"
        b"O>Ahl+u2`Pc+;e7;A<saK9F=4@P*ePgDfcck2*-dwkC@wysMr~4|X!_IBZ+1mLD!oqKQs02Fuk?<YYg_eE1`sy{|USP&#Wj22*=$IPVy"
        b">#OtZ*)g@E1!olzI+s#;<06gEeVwDpTJjp(z>^U3x~JgmB#5o%O8Gb6#-pSBi*BBpkdn5GuF6jD!0z8HI4VKlvNmy^X8V<Wx35ql_wK@"
        b"`K5;Y!;SfrQ+a(d5wp~Cht7d<9{N+Ix0|z{&TP;F#Vc&oOL!9LW7;B$`*~nET5`ViA@Sz5{bzz6v7fE{f{P4Ff6+?)Ddrd6LdoF8o9&2"
        b"T_IJQ2v1_cmtR846AMcsYwNx~g=FRj@Sk1{fYnAy;XxZvqN*~7rT~CUFVOCO`PmJ@&a@0m*|4Z)jX=FD1C@2lv5<Ozuyniq#A_!*#CDa"
        b"#(JWx8~Rp8y!QVb6AESR)4Y(M`L@L3s-@0`7T{d}-Efe${2MScu<`UM!Kj!3(vM%nsqNj)$-*5J_f7^W-4jm~j<<yx=S=$dIlu45)9S8"
        b"a&Bg1#ZQ#<U@8#_nfkaSB&hyP}NwlZ8&mrn&z>EyuMKC7g11n4o21eD<-hV{38l@WPUKHlR=yS3$!`mjnhcEFx)}QhpRCSOTBJt&!eT("
        b"XLSfFh=a2Hlb(6>&-pJ(xp6^Wn!_Rtamv#-(Z#R?M|hpaLQL2VGDixX~WXlxn#xa%kzs0_zw3Vy0a<W-G9l>iK>g4Uy~>g5ij(W9pI#g"
        b"vwPlEbMQ7QcHq@eZIEjndSnX`M_waU8JOpBl)KluQ~vvRfVEdPv2N*^8E=?dGf#Jqoz`!ZuFjiIy#JN6S7qqUmE#<v?V+5IJ2ir$zCQl"
        b"~-I5<I=iM9nk{UlJm*Azt_KG*0?C&}+6u%}O-la4x^>2UT&gK_GqJD|2`(E;vUHKcR!=b#qZ9e$hz{i&ni>bVycl5BVq8}1||LgyIl3n"
        b"!GPkPcj$_^>f;1USpIB=M@3o+c54MMpj;lx;MsE(ZO^zU}KN4y=NXuFi54+v?kkJ;Jv6Ji#&(|mfoqwIUIEp;Hh)D|r8oqbA*zMN`Ud~"
        b"$JBnX20VYOCE#n}1f8e+~>$*pd$EFl%Z=KP&EJ)&Yi5oy$2%#kU)$8SYZYn09lcO+@HImw5*q==OE;_>l&7m`}_r7uI$!nz!M(vg0+|0"
        b"j)K4;!>S*QIl3tzqFH#$gv1cdQkGK)&2DObJAdRH3#}qb$7d4S+a~wI*n<FvR;Gvy+HTO*mTdh)gr5x&rS5MHLRM;=N0Rm#=hgDiWS>N"
        b"nMs*{(!{Oo&$|O|4`IuroAy)HJtnnz%Gj05OBsO=e7HGyzjc=8cvzw)t4lv(iBd$%aP&)ljv;;U`rQxb+pqS&cXq~nLKC7EHAvi#NfI!"
        b"d^deYr0ev0&);q`FK3Po}su9l?cGOCW3~c>kL1x`Tai>wL8(#7V3HQFX1RuXwWuii+mcgzOa>7B}E>46%5wfqYHDTrzMprCo2RLj^AH5"
        b"6>zj0!PXecpp^)1|T^zI_WpWdyGn7)l6ZNC}w3wWQFQ<~(!2<jt`*Y2#}eg8kFQI*a$+4~jc+eGf>*C4EBN5#&-hBD7`am9n8lGl^oSD"
        b"v@*I`gxy2URKW61{O$gp#N+%v;!A<j<s=H5Vwg>myA)4f*M1#G7C60@EoR8+5z>W7=r(r&f1h_}`;ff2AhSHNcC%{Se^UdL4z;?X?9}M"
        b"VZVtWL*Z1kriJ|=7SM&bZi0y&kGZ@mZZyK<#1Xk7Zi>mWY73_l44M4#t@jn#2NI9NSqF+WKp3+pV{c()D~YCI^R7p6bS@A8E_^&)mL;0"
        b"bLwBbeDvIrvY`0Z+`Lhm$DSJB42se{`$p8i?(IfWdfSoeRfA2vjkYp0tyx{3LloG1wkuk4xpZhAO5;c(2zNN%`KsjXtCTH9qO(N1yBVn"
        b"v;U}(Pn9J1Gi!Kl(>ZNN#zQ>Fxp8ue`2^^oBtb?avKc2sTw;oMS2+xx32T@<RZ&}uWBK<F)*2bP9(reGe!05=doGP0c8&-790d^1Fb6A"
        b"yA-8);G+vD}@vQFpjhDCLCdEIl-Ae|^5>ezFwm)@M`n(^un?;Ah9>#dLwIOx0_6os{aTX$CCUi<Xc)KsbYCHZG)@vlGi<!6hzNq3Nx_S"
        b"%Ebr_4923q`+S5`Szq!nA(}{UfVC3h>BlTC0Yx74dPCIx@rQs8aI^^<o!utJ>bSsVW*Qn00frB-;Zu8<{p%@oD>s64J6@*pZ%b68hIm;"
        b"%kqGn&<DbDYqGmy9yB2c#fR9M;-O8L7OJ(!fwLjFmvp8iQta6h`pr?x#=MScz>94jc#16OzI7deFHSe#(PW0dg^B^MD%p`Xk(7KY!yWS"
        b"Owg{8wUwmY@{;3hym4yzB$1joe3ZN%38^Ty8bEbR()*N$ro)I%_Gy09-P}ZARzlInV)JZx-$8BVONso`=hRoX0UbkUu%LNPeCEfnr-cj"
        b"q{rVRFn-?{k(F!r<%P&8teem&YJ;v8&cjh16?rp5%tPDIdp2{1-K}z@u;5b4UqKhr?U>-J>93GlZ1pMLMi9+abL@RpQ%OCyH>U~sdSQ0"
        b"(5Cr1=GGg3+l_Kkk3seICqYO$K5XdaBq&z<Y#%AQTWcwW|`9ew%j<BAkh<H9%di|#Q}YjsT#xv;pluPv)Tv!t#7(ms$7pHYR%X5&Ff++"
        b"Y|bE_@gYMkf*?xHQB_sDDR5EGH+4R~ng448%^20`zG=X$ap3-kJO~H!7xVCMd0?Uh`~BE5N83zE5<)vPV?d<7j=V*-~lEcX*b|Z)bSdE"
        b"BIr<tTtg)u^gY3fuzO{i4-Le9Ko|@V^<g(F{#W(89*jtxYy*B+&#SLzn~Js&Co=&J7TFmr1k6Cdv->A)Rv^(ob5;nY`K&k=n8Hi`9|+O"
        b"eNvfvmfXvW${l?abZT8W*U-xHw*Xv!;XoBBv#5G-yr8u>t0tb7F+nbYOnt2ia_DV<6zt6_sGHS?a$~0v{tR7vBGiD6NXI(@oc0jE8J-a"
        b"y<CDb9iKJk)rGc)NG{V}`)jr?#VA&H>a+D3j&kcgPqaQVQl(C*^Hd2XukDvE`yDJ%c@y&|4lGoJO(1od|Rx*(loeTt#Rlo!DGwAS+azQ"
        b"3Hogj;wiIvCGV4O5cnGio6lQkP^2-Am545sEQ6530F=%G4YuxK9QXY)6Xr-Tno<-MHqZ9{8cC_(JPTI+N7lS!X|g>1X)+Xz#l>YL@o70"
        b"1&@fdGk4YZbHz2O0bUm0Hxy<W(s({d4n^O*jSD%Cc$umRE|!*haG4Qp8!ZuMV~C^y+q@7>T)|P`0=|k+bH=-fKT*_vlZmO$(I;Ni$oC("
        b"t1ep_|f{llX415>8`mLo-Mg_8#g1Tk%w8RirlHFh_Td!bK=3qnG2{MBp1@!Y9?xn+Uc1buT#Yoh0FL_HNYch6L=lW>9{b1N5$%^Km`7b"
        b"N5(o?IAf^8YgK`Ed1S0iColzIsYC0nZg|Mr*HNNUANxjNeVSP=T+lwnkh+rDQNEk|xxss|Cqb)a(F2d3*$x^ki>ZpOf6owA*LI58f6Nd"
        b"KS4rB6HQpW975_iZ5ZPGWVWZv|qIr}Z#Qe`8qOlGCbv@v~tU*PIXhuZLrgw_SJ4AFmF7%l_aweVRL{6`6ReE-wIyl<5A@%g>ll-|B!EI"
        b"l1)J^UoKpSik@CWG4Je5+|-^5UG)z-N_5vh?Ww{Ye)OUtd;-bu5pVUcB9nZS^>+dDmCT%ng>tkzfBcgKg?j&#QbRoz8yiE(qfID74Iuf"
        b"jn*8AG<Sq1F2H3rLA8xoacGkdz`l0224t&vMHVpwm$&AuF|Jm~sgW;Qq5@LnCuCW!{<%w~a2JiO(>5i#8_DzG7HBTR$5$4FcCKDi`=xN"
        b";uQF6beOn>o)iZKsC3uEl77ScLcBuNjW>-59QbvxK9iruzy~?GIg|hEKGClKJ6Szj>`2NpAC9)5{zjsgFTAwdqxCWxC70yehzM8rmqQW"
        b"E|5=;n|d*g$VCfKXdKI^T<AeGWGcW*+lDEtdlVj5u@&E)Ua#DVon1cWWx1q-n<I0uv~p5t*ilyuF@f*Y@1Ce=8<LQfOUU7HYifS<e3`%"
        b"BML0E>;8-sb=uYXNy{iMU+P7-;_MDso@YNcX!)ezlJy)5_CgAB5XF~4I#_2h2&^<5W=;aUefs2#f^;h@g)`dCJ<OHMt<E-rR_3>RBuBz"
        b"qJhrPAxMQe?CoQdsge{=h}`Re@-M+JtNLgbI%@2}Qkik2)0$=J=i;@+mi?^qQ0FUIN0jFq43GQlu&Nme?*Xm4Xu_%+oXtXe@)L7}{^vs"
        b"gG(rO5OEe2JBcgou>v__+j}1x1L<26wHfCP8GxeAw`^IeZlj#S&X%Lle`x)wU&Z#Qqw5&*VRnQyM@|I;baw#6<dGb{FlMw4QZI;Kli&5"
        b"k|}P8BH#W;yrD+l<l+x`#Pe5MY^t4q-Pv1kSCY4B;hR1AU;|?Xmj5)t2Bbb72~nwVgIhZ+VzFSFQToUs0&Q5GH<_=4%X~_rWEsjcMi26"
        b"vraSCUVm>^4cvTc{&VeA$!`2_9bgC->tO#2@#ZXU{fC6VSep7jDzAS<Vd`Rm|H$4+hyOFIlk*nzqxay6Sl;2i$)P_E9=l3htoEL}w)n1"
        b"L2~P9%;Kh;W5#3=UQY|)n4rK$y62sF&nef&g|Mk%|-IN`gxQanX#B7Ar3mE}vez4vn(wL9lk#u;R6A5ezN>>6aJ*SS|kb3e|_2eesbLd"
        b")}*W<a5W&xSk0duTJZkb-48|`jVn7z?Whw~#{%SzJ(=3uJfXq|ICTxp{&?Hg5B^-|<<-wn57;|&{O@7!DLzcdhE-<F?9)ET_D;7s^t^Q"
        b"WQRi-iG4NBXN-?A^PMr)A<e0w1RNToB)qwH155llJ|Cn}r*6e$Z253hx0LeNm?uiWq~3OAE7;S^=qb`RKsS7aKJ91I!jO?s%nY-}P`O;"
        b"ThFmn%nwW*y@wLSGTK9MA3JjrCgH=S=iM6JEo>@2wq(9`sQ@^)Awr*aAx{%Q(2rpo0XNd8I2TJ$-jEpZ?1nh+xeIVS^tau*VuRqFroO5"
        b"n13b!)vW`CHRM5WB2^o$VBDKX)gDiuz#+YfRFXJK7?{DymZHQULO3EcR;TUY`ZK4}p@|xFgx;G-W%I+v@PJPHyiXD<CvrBeG*IpM8c4P"
        b"B1V&1ZnvPyJ@Ts{$tB>Y}%AC(q`&A8Vk1L<I?0owo-#D`k=;&mTaDnkPVYJ2|UTk05XS!=OMSo<B*6p!w3X5HW71NPA>sES)?<mQ<=I;"
        b")DfH(_QkE_l19|=>RXed=eXFTsJ`+dev75k@?wFi&``PnkqiYEU23lzYGg>#kExObO{KZ0MKZhu)H{tJQ>@#}yUYcB=7b?T}K58_pOV;"
        b"tyh^5VjoEHke*)1)Zz;2or3I$<$>L5bqmS+kjx3?pbsg+_+WLAQYLZ2>;cy`0GE02?B9=5uiB(v>9tqtHzuApmhawHq1h8tQE64?Ibqw"
        b"XI^uHG6)CJ{O{pji;B%r@3%xR9TFZ?Roj0cmFjEtgSe!E+f7l*^Yw@lqBFi0+uqE4ML#8Lt_cU{^^M{Xh#HkBmj;L@rxn)@RHIZx%8aC"
        b"(auuLQ(t~CjPxYB9*BCBJRLNZJCi#0j3FqaRz7Zdp8u`vMW43eo0mF`bX@o+Ju^jK(be2LYsr&X*+5g}*S4P)Wbbh1*S4RLNp`%q?`Kr"
        b"hnjp?7$_`UigT|BtaT0R48Y(PK1dsbmLu<^Yh(V1awk^QoZTy*<@YB|&`#1ufv=F1!+xR2TjcRmNpn?D$XYL8yx9*w!(Nfy7fFA7bHaw"
        b"<8uQbTYy`4Y6KnssMNaCwiI6<qXisrBvDz(CDvJ+cGw`~<{X6jru3Q=3}_68#>WBv?z>ek2a)Rs)PLr&!2^K}k0F5zMBeqk4ZnytIY4v"
        b"Q62?m!dA{jX%{YoV<0k9&)kAE0P!vjP4(5g+0&>5I9I=otU>{%FQS23G^Ffc|FA#6SyIslf6`D%_xLzCf<#SGC$Pw8FWKb!4W-Q7sdYi"
        b"#FHjSsB(7#IaKwzg1H#Y=az~&VW}LaS3;pTi3R(<gC{7a8dgW=y1I6etIRH85;h6$9?_|iZbh)9_kX|A^ww;>xka54>4~KfXZb*R=~w>"
        b"8Za|vnI4syffegWkKD98wc33!*EFnH8aFoXcO6RCCa&h$n1;nYgYxo-T6xV`m-N22)$a~1Tp%m@W^Y~{cdEE=HpGaJJI%y%d%3%xmGO|"
        b"NzXikJo_ye8KXs@#CtK3bzT3Vpa5)CvXW_~SaZDX7{_b7um($ODfJUOX@^NHFl|WtCRxM;|id2rwnu7LXyGYA&W+^jlTgcjy&3K9qGU*"
        b"xuZzs&hZJ_G1PtWx3unq)Byc4^w7-XNEdxS;{8ajthT)3az<zXK>{f|Q;Bp2|QHTm7}tDFG8(xfy(<ldt7!=>RP6%*)t>+?ET3UrDHLs"
        b"X)+j6GRDTrTd?Ir2&+6(bFLO}?``cO%6<E3I^m!Wz-ZsXd$O9K-t2OZOBUGq#o1WQ#iPjZRuH9;&th1oXvK`Wp6RJf?X*DDpbEFA=r4V"
        b"`70%k;2P^=~yMM<M~7O>P^T*3qJ5!#GLP|-KDdV{tPqV%@y{>3eV~(l3D|6sjzyn&e$PcE*e@WIIPM%z?)Wzk^7xf8An-c_Z==?2VT7`"
        b"F%xc%ApljlhlsmR7}k<qv7gpZ*pskq3-M$6hX(=Zdb*1q`We0(KB8$oU5AFCU&Z{AXs!2mV!r(R)BA`t{!I53&F|L$ppDi}=hrd>lsYA"
        b"vCuFMd9g0$G9!jKU5z6K)xt-j6`I2UGK6R*^n6e04&M{NdwA(hZEP17Z4Uc|VzqOFQ(`B;9=vJd7M;yd%<qUW@=|w~E=3%V+xZAO&Cl4"
        b"B-A$vj6iOBO4WX1?4u4MYTZ(`#`=)p$K8L&HQ@0ym|X6{CSojvNDL#CJ~Zr@tBrtUlUzaJ(zm18%kP0RIn57Hkx4)A{;XP3BCUpB6K%%"
        b"A`E<12Kw<R5k2l*5VQ|E+h(eF<6rRA2g6HS{m0hM)fV-(Q!BYm5GO4ygU8FDI+~|GN0t$oliz!hcK1P5iGK<G(6?{y*Ln{-0kh*Z<RTz"
        b"4Q;q^)g33`VYr-XL(*X%<H)BN*%3OOKHdz!fhKpe;BSOZ&r>WqF?T>HZs!>1(f-m-h~)bl-F_n2$_TdkMF$*ZaQ13W3<O!@S$^ki`(Yo"
        b"kRVy)jq(zeQ7{pQO{{(HyX&DFBFa~`@s(^0RZ+!k5BjR{8OZo9oMc!7De<s;LY#+Sb+fS25v@n&%`t7U>ET2V&G+wFU(;a{N1;=8;c5f"
        b"}9TSokuu<=!`98fzf~3ft!(+Xpax9P@43w@!Z~CfI8@_r4@S~D%tdII~gRTLbl1owy*b8~BRW{XNwc1g{r;)cdGv}R}n&RyOx}YuV{49"
        b"PW!?jbQt%Y1Lgza+)uaU1#<HB~`a@2bErLGPHe!~<|!e!Pk51h|?Cs(1+1q3?LKlZI2zZUUbI%~3HCSan!<<q_8m+Sp^*q{AEju(@1;N"
        b"M63!~l~ul#Zc7vDYd=<9z|c)J#d0wiw@*HDb%?LdNT)IJ=i`je@($ahnKzn1eNi%|>m3h#Sn<@UiqB&r5L5p80PB(9^_qG$uk+f6j;r2"
        b"}tW5_j8?)c3_5ANjW}i!iUI<(&@?u&zp!=zxGY-n|ONv<aigT@1AbxDYG<|6UTaUt>)6Tit(mA+4@}HYI4pD+H^8enJ=GjPT7E-0!hdH"
        b"Q7Z}?jDwom#H5ZI6Cci6UcSnXJh~qU>as77D7Oe{aOpX>BqAF78f5tVg7k$73A{V}wC%uOJR43QRK+0PECon{!+E&k?-HK3{xS<JFxqs"
        b"?gLb#5W^qzW*{^l6?!<>nvxU_feO<@$?VjOCD7i0k4t*}D5@f1Zj`79^<W2Ezr}WFG40_gYd<PqM62JNiZ2C@BLbxV>q#+<vzwc0g{aP"
        b"%v|8w~C_1gEb>8LRCpFa#{UlD)t77IcD+6Mm770L~N159-e8>xVF#5BD)YUq*>%ri@43%j%IZlc(-EZZ9@+i{O~oa^g*R!S+>^8HCU>t"
        b"g%NHIWa)-|O<)8&(f0=6Wyd6!2W8=;3th&Y8+dK_8~QYg@b0RyNkoBXV9P_bE?MjN8q0;rq9aXzt4+==J(*@~0Y1j0Op4=|VR{q|uXgl"
        b"e2pZi%eIWy2h}yFFx44ZWlONwW{i6<6+Sa|5ie~+MyKIy&rNE53U^DnUuT_9}BXiRhOBq@9^6lB|jqB_JQO3RS51ADZ|WF{PgqG+Y2n1"
        b"kPwghVGGfj{czI%`Oj;^ww7PwKo$(=&0pc?-~R>Z*YLT#K9`oG5~y3;&IzSsSJ&Gtv@3RSdkfnG<5&8oo<Xe0wk5yZzqno;L%eI8#n8G"
        b"p;q%CI+2qXu>Ft~MOQY$P1wS;<4KQ%m##!rJ;p?>9nGaQm-)D%wtNw9$q^KglK8BI`J301r-I)5yN-eIr`|@!*?kE}<mX1uB0CU&qiqX"
        b"<Ny}CSRXgpf7uJs(w95*$L-_0IWl&{a7^fuovmdWlbZzewG>GwBICHcAYEf0P5A218@PsCE#`)kfw%H~hvSIKCSj=g8Ye(q1r`4O)8*`"
        b"0R&dg}}H-4EQClYhR7vj2j@B@MM|sR%;!?tn5K7#o+%=I2Id6cbk4^!kQ!gwtbL+q45Gr>gFz-eK<Q)^VTttkKbR|1hQY-26u?yz}k;="
        b"DSxWC$;k9C#j~T{_x^<X!-Td0J4Jr;j__&>%{)}lLSH19^4S$Tox>4zOO3J__E6yH2fd{{|qm5cNArbe{20+mwvquFhp(QNxG1%H_X-w"
        b"bgi_-rJ7}<c7ac-My(7U93GXJ+?svfaaBupvE+7j;O-vc+EbgQ54am{QS%8Cng#mU|7q>>t~23UHC2fH@*(FH%aX{+Y&vcKIX?WCzMZR"
        b"e$FI3b@0DQ%82~2Yr|*X1etSJZX|$e&Cja#kptq?743C5qYA7`#Ez@09u;<j(E=+b5BKKLlj*J`JqP}jY=s?^FzRo1K-VR|A_PC{whgY"
        b"-SeEB;GbvriwL;NSU3Ujn<d!H71Ut)m#Lb&{#Acc{-VnX;oZ-xD;96qjmSc%U5@)OGV4&;|QPb2>Qw~O%LsTS|2+n%z<iC+0!lcJo{H("
        b"#H-Sz6Jov|01|xm(FO8|aJ5b$fn`YCB~B%DX&IiaLX#Fz*~YsU&sc)f(~TAV2%<`!_R@V?ppV?CGwPa2?%k`KhEeLh}Lig0?F7ar%d!A"
        b"%Uamh}U~DH_vcgF8s&ffRk{t`ET0dUlM>e0li(#5Y{q98VbM8rb16@S$2F!>Ds(bjLLHiDc8N>x2yRFdgq*EgPmG_NKAn#a;W<&uGzGU"
        b"O`g<xl>9aS_Od>m>z40rb)6fImuWF~Q&CqI#7Jcl_ysxme!F3Ta}sMj+a0`?-9o#8rI4V9*OAB!58Kh{mlm1rv&Tov3!c|Mxk53Vh-+D"
        b"guV1+fHPxr9LdhFrUB|=0(2qqweC?Asd#hf<OMfyUJMW9X-~T&1gZ{THz7zNE{O9#}Fu8;<rTT~YyE__!3i<0^YaI5!4gc2!-h0O{7ys"
        b"OdO%MBm8vF~8eQSY}{=1Th`Cow{&y_RDF02-J*0xhUSB@lexT;NqFV5=9KuY6BaNZAVWE(31+#QFQ(uIxAW9``}CWz>{a(h}s*EjTVz_"
        b"I2p8iQgI(TvTAdheZk+&fD;@^cDd(<iH2o(o4k9$8AS3_NWJj-K;Py?xrZa(Lqsv^>c-06o1EobK^Hxq{mu8&l5Bcd2;w{k9ov<>;E)-"
        b"ndSr@+&q5EKSp^BM!u-=IEGEF6cagn^&3#0p#J9bNEz?xw$RFr^AFDci?5yL0ZdH25lRA?K&%9XX@@t^XuNdEsTjx6=hMD-tQaZuB1Dp"
        b"b6m6=@(@oidc$b1Wl~rIMu%`n&hMm)6l|G+SJy_xD`}HP^6bp8t%gfbnOeKVgZ66u{4{!DghND`)ecf=ch%gYL^t3DN>=hmVHW2^y=JM"
        b"b#fo$FtV*@T@a6ugv9<Bc@`h$aZ(mk_Z99{~5U@J<Li&(gR>$kaixf2W?2LiHrM4+2jcEP+;4ryn+D0tpbg4{Y`&_lI)eRdN02b==%gp"
        b"NT2?tzabuDU1%cK2ME1tiL=o!y)T9!1cebNeKBV-JyCf5|U71dT{w$lqddX*8MLE%G6kW7zW6@+zwvq5SUD_lrGs6t~kO8-t=VmdSeJt"
        b"VRz>;dyyVh9%Q7vtk-^{^x=Z7wjabaGv;WAoOYZq)l?oWV~>u&Ctdphttbn_a8VxMkK<*^yp+_}Eq1a6H`d{M&q>Wq`yT<k4FBavVn?p"
        b"exDdDw#zkoM2dss@qHpi^VhjYSA2XX}m9|#$94;-`r}}%unY+CzrQby<@1_rc_tjMjpjr)2<vGreJr(K>AV7P;w(WI)A-x)VXTkk9mpN"
        b")q!U_&Q6adg;TLn=j?7+QfWg*Furo+|8KS2O0I6JDH<p&u5BO8$}FiHEr8G{31eR?FnExNjvVg@3y+%=Lebzv!bAiEr&NeL5uyI_fY_W"
        b"QRcT~8iO7){nSof7LG4Ek@qs7jMm>#@m6?O2-1@YBO$*EZ3}dr6e4lg$&pv`Zj-GL*jx6>yS1v8g=j(x{p5|UmUki2w*^e6~6^OG2#;O"
        b"WiC6LKX^|&gbXi!?69Z%MP%o9_^&<qQ$CS02s)~2+^MF37tj;<t$ZmM<71^9y_L)%4eMc}kPmRmWWyPWJmMKOj~77%q$ef*3;>5amWRm"
        b"!t&c}&I9x}6Q*c=Gs>uOUqUbPf@S9W1=Cw2WCNKvQy6c_@#766Gk{)yZ=yB|K=2f}Yf7ozIV2&Mua7UuqJoX_nN;74niT2qFU&am+g}B"
        b"BHAXJ+v<{ZFjYGJ0Z(7V-J5;xG(_=4mcJ+$88P7P<2oDPU?@+*GTbUY-6T-+JCdW!0~w8r>>5|XlL^2ZGu`JjU|(lYlPgH!65@mF<ad#"
        b"Dw*c!jRUqSwsO9hGzsW(C+6&?g??O-Tb0wIowAC@9j-<5O5d`&dCB?zWy2pQ2ZwbbhDB}vj+4a3l0&_DlHHRdN_ZmF6oIxfzP2v-VbT`"
        b"GKB}Itagw9PIT$^#G<eyU)bKQ#|D<v|H95+?rS_We&l@B=w6bUUD`PyblZ%|!PA{yTQ}8K_>bfH3e1{;DS+G`BjJK(>tgKGqdPY3*sBP"
        b"8rW9$U=M#2zP6bC*Ivmg$$Z%`n|CQ-9;f(<9LyJ9Cp({KIFP<Y}sdh5U$ar(Aid$-&gAPd3740ntDXld_EK1tl1$g8vMH?Y$CK-d1~8Q"
        b"?z?=5q5ZzNUSpRt|g9zM@9{2$*}(+dK-DNYlMpUqCP#n<&=zjXj?=cmw7F38-h;AxLV3&ghGCg2r7l-}c9a;xkC@rzNHUzs|=6knkr9R"
        b"SBEl$R_H{t;JgdK93f&{QnfT9ba^uDYtNz20b^Sh)xz(X<7w1ni}cAlB)SC#Gu_-0N%nV;VnGd_CR_@;ifAVR;ifRo;9asa?dw*;`(Dw"
        b"Yl?LF?zxIoc}P5Sy(#+D1E>AsBx^FXFSvI1UZ0XzY+ZX<E(>EF`z|EBXq=$D{`B!qd<pS;-dmUaA!;vob@nI-U@|0=VlqoAnx&iC4CX1"
        b"LUf900I<!n%sj;jr>VQ_t(cy`JU3)yZPO>hX9%xb1_pk0c>i7@dcDap~fwQ@N_v>3t)eQb~Uha3DpGv>*M$R|$o8J`g&G+M6H#y&{Kgy"
        b"B`Wku9qe@}t_0^|OceKGoW3zF1?{lTMromz^>yZc;w9Xeq(YqGA$-MOz94;5tI?s|5>!a<ftmCt6}-NYk5mp~2)i}$#MVd+knA?_3SOV"
        b"~A{EgSXw5$J)q^j-MKRJSn}`&%e^JN?fezs735x;p+o;y*O?%Z$GSga}$kV*tm$e(muyVYdED+6T`S4UBX*NQb-XC2XpmI3*sc&~-Wpv"
        b"*nXofMxGM;GJb_2F<7lZey-ak5Nk3!F8@Zn0j7l%vech?2gZ%d)hbh_vdQkRPNa2lQcp6j;WCzb3BpRdtlwnTWUL%p_Hki+Y2@Pkc+VB"
        b"qoxEitumOCb&l*iJWI)yZ+Q;h(AVA#mbZDMjai4xzzMVB$;Au-7=e$&CP2bk<t21}XL>AL7K#B8!l~K*Bpz)R6_Yj-0yFqUu=QP)i2+2"
        b"YPYXACIyiOEfwueV@`s&~fls=VDr`?h^*P?wjTE4nv!)&Swlr^bVBIxuoD7P3_Dv5k+C{|!V<X*!&gt<fL(edA#yBxsD(!Ifvg^xCGPm"
        b"Bzp-47heGNn9<^?(2v8h|<)`{B>`YSRU7cB@@#+JgqR;xYC+UHHSouLORmyp{D)+SK=5ficsR@(MzH0P&$RHBHyvwU@2Fc%j-h{?_mTe"
        b"(n0>@u2x_8KOo&BH^;9YX$)oZi}5tq{q0RR%V#mPD;n;%1DKvs~NYa53Jb(zi@wyX^B~PEpCiz=)ZkbL7ma0ZcQhaM9g8A<2cV<n@m_E"
        b"n4dmQG=dxr4>{*t@cRc^Rvg7)5lWd`qsd)rS%C&7^EVmu{R|H6c!4!(itQ&Qz)Y0CRrMf7N{B&Ym0_dw)yIIez8tsA7JOqDOYP&N+>P7"
        b"T)jgIT^qJ8H}|7z_fi$Rc^xUvS?+q;)c(>)vZZMUou6ITcPc-L#-_h?b#53AI6zF&S=8b-Y}8!ZcnrqiuX<&h?#tlA*cXLH>Ure<1iHm"
        b"pc)=f_3n}q}t_O2vUqKgyl7H<NBd2>1*E9l8RCp+i(Hy||H{|;Ch?A6&IquN~m?f~3?g}>eJ|#srEI#2^dJy+fZjh>XQ(~p%mpPwpY>m"
        b"w>c_6o?5g2IdZ{%_N206WQ1;3$^HX-XVD=mWhikaqd6CG*oUQjKz2+N6xX=A~ddv1x*wMoiSZ$Zl7B7y;MVKPTImgl#b)YhZ}&0!)IRy"
        b"ym<m|CC2kL<7PfNV#dkz`iXDNcLl$k&6{BGA&py@Z$Iy5W=E?A7pNJ0PVJ32Z}Gec9A-sia}VSPpdm5k68e+PIi6?s4y+zlM+GELFnBn"
        b"s!qsd%uQ{EJr2jWbi#q+IaIhG<xf_PvpE?8G2#ek3<Be%P+8romy1PM9Y0}_6dITcD4UN$eMFpzWtg#(h;F}R`P%g0ckiuO?z8mZ8ha<"
        b"da~D~5g(7FcS0B?32`_uAq+ufdK)RcvB|^<e=<Cg1?`I9phE&;{94m6^*$1DQsht$ERe?S4leb58ZCW7QZ}SkDpZdKqmqNvxzBj){HgJ"
        b">=RGeTfBRBnYWZfs*l4aunH>8Q-vSKh$$?Hbb#l0CNIX)n5_LC7)T1n=xw1#tsKH1rV<v@@S=iKz6=<ymQ$;SLV_d$>$ZW=C^+D!z9mQ"
        b"@w5?HZk8<r;4W$~0M`h3DdMoEjlA3<CNL8p1P#f{lDPGbA!Oc*Mzng$Lh<d6m;D!57T$hP#s*Z}`fJkVKJ%ckNxJilO)Kq(m!cZ*akB1"
        b"$sauFh5V2+d4%eNCQJlQU*fw3(`V1!<|yQbvA5iibC(j~iW8atFCDmLIbmR}3rD&4B@WqkF<&kH@XZmWukrTX|vd`E`9p`9cJAI)S#@#"
        b"IemTMs9@8U<(HV)=1f0fKknFV-^b9YZO9CZ4pbEIag3u+#ynB4b8`Al;Bq(>Q3vV4Vl1Riwi@oWD}~u8jziOAYKn2M&K-m&`|U~IX2Os"
        b"=+H(iZ=`ogF6l=B*pb$pB)GXW<jU_NvOZ?dx#>gG1s->&ElD4)<(Q|*xuhsw*{I1k2&io<scT0KQqXu>?nDQ@l#s_sXH0c+%kqg}AZ?t"
        b"<OQ6Cu@#WJQ(t0h3&zgaUWp-7V!*%M!hB!-vKq4E`XCeHPx+_iAP<ue6s!{F`&IZPgvFF5)WFKUdUysdcBtONtgF*(B3!_cXVkVzFns@"
        b"oO8Xngy_5+k*c87GTeQ2ap0<dNcqiuCmvEDe%bh&HC$U5hwX`!ohre<@CfgW#lXczGtX3=(cwe08^MTZe4^6l#+&C<@HMR-zG(j&jTBG"
        b"SNlwl$9WV7F{J{j|j@xVSFH<<={D;|A~U<5$aL)8_Y8@be7r-pW~X3<4PI?)k&YX2wWu_&N?(@0NAWN-H@o;sV>eSt0NBI@xR>35(pVz"
        b"Vac<VF5xxap=~?joSzPOZc**3^0!cw`QK(*V4USHeM^6th0gT(l}Th<|3ZSkDW`qUbXFMnpLMUZCHpX;bix6@M<MAA6*y*cp$&MkX2pl"
        b"^+)Z@^q?MIkd;A=|4KCpxP&-xSC|aZCK}F0fr#?(uS~Psf7Zk3Ceb5`2z@;xpf$wcLA{=|B%hqfQl;1la|O~zjgE$3(o^4PzWYgKZ*o*"
        b">Zjk*^*#_;IDu3OyDQWaT-om#nV=w<RH@%wqM{c?oboqberb9|Rn2Q64QDtm|@ZXs0Isg9TE|GEA1G(@Bw80b*;z3+`s|RztC%u^K8gZ"
        b"KgOJPo0us3OH;R%VCTA3WB@?dU{c*9cmY;<$okw3FIIQ#rX<G0+$qCW)FU?HuxxIHU#f?iU`ffP^@;u#rSk7NSyplPI6G4YsQ#WXWZ&`"
        b"015UcnR)%g;%Yu}UKy=|(4!WDmspxjcGF2Tzs@ypqW@R2H=6u1{NEeTMOfrHx?4BbZtEIC_D-x0$+skPoyoC`^8b0MDY!I(Y=4d}wy2l"
        b"u9g9h`0u}e!d>oHC?VWPUgdH!<;#tyP={x9h^ZkApn(KypTC!bq%&nXzMEDm(9q=1c$l@v^bR|Ss{-)2P}z8wc`aEOxP+Uya^rGD~(8M"
        b"?T@S(Lj@H2XJeBCn@Lf9K|oyz9@UN}P-wZO9eG4LCw;IizmqXh59X!;39xwPRCxxK*8rLx4})j2_*zYPMOWgCG_Fw>k>xKy3?<3Tme9)"
        b"X0Cl9kNn(u+gd_{)NVZSZte?q_arBHmoeQcBQ8hcCwTWW}o;<So8W-G;N0q@f<jLab{%-)Pn8@xV3~46ISa?x~y402{WUA`Wl=&R(no^"
        b"K#M=|E|YN73`Ns1IJ|6si&o4yiNli23i&yTdoU-Fg@As5A|AllwWbx?%voNRV3$zXvmcDd163717j;q`ZCgK1UIHYEYW`bAUu?aoYV*V"
        b"E_0r*Kz1CoD4tpt6Y`ttj$5T-Z^n%oQ-}(31*Ej>?kEN68u9C!4KFDT^{*Np_T)Zt^^NX(2yy?&S=GYb@RZrP8Y1K@r>J&E>!sFvE0Kb"
        b"i%xgQxtw!Ke$nq_AEfNb9B&JzB2pN`8+-t=*kR(uTR7j4*T00&h`gzK4K1@QrF&AOGA?fYf$3@tz-Em)f0IVY5ypxSey&4Qm2pfsU}-;"
        b"il&sYX}CDku&6gCUSm`=LsJVmp#}gO9TFyF+vMh+;Q3i?Qvy9Do9p+oV9wWn`UNK3?y@+aGeA1t6Q6GbX55a51?x9@53wXrJxDV`{K_l"
        b"qhs$OrjI*v@X+ycp#CCJwPW?uoq_LvYjDRi3H@QQOj&)rI_@KYC2`OH*Y$-DFYljq`eV?UGz?>Bf#DkW$t<71Jbw|q8#J%=&eyQ!08Lo"
        b"*7Tiz+mADp{_97kYlRidPe7WD2)o8aHHy0-m)pw-@%XdwfP5d51~mvqwk9#$O+B49kETINqe@nUFcA+Q;CgkM);rH4|_`skxuf>XKZ=|"
        b"SJ&{K!C^mr*|z+3RgNj<1}0zIg;F<$Rkb*A963bWid(hVs=p=VPF{uqLypwjisxEk2_T*$zqY+Go(J@Dv0nn~w8(X!w)UJ2(VJA~pg#0"
        b"S{>9hWN#xebPDynbJt&R8k-hL(1`e8Vq|f07RFnAF-l>QZ-cmcyj%-O6_!R%kytvJnql`=4F{~>`y6zA**Djp{ru9xlf-rIxm!YdzZYm"
        b"#P*_s%(^OSTUG|LI3AA!L%PUu2_=Xy0yY-JVrHj@hIhB3;Qm7lA|@s=Bm$b|7tljO!`O76`pV!)ZgdjIH!wBl$<tw4X?|}DZ{ktZi=gK"
        b"X70EBf&%Vt~kxV}RW~3}{kl#1nER+68RNg3`(J7|&T0o8?aR%lJs}!x=!D{7v5sl1S%e2~RRK*2!e%pH1QT%F#y+mER0kJRy?Z*ko!<#"
        b"r+m}Ap((`)KZKwzejavMHlzCH-uLO|a-(Wi<2v3TwBT?8w=V|qgLE}*}~boB;%ww;vY7qWlviiDSb_KA6~3nVO!18Kl;r*wqMo*LClx("
        b"LAR(3p<s5O*7<on`goEW38Cyl2wrnptn?u&q{1z?qso3ZmC-5^c!#8&@jlcR9!`MyC1%-@dSE?t>f%<;y##n5Mac<2r6aHb_N}-&(wAJ"
        b"It_@p7je76_?vfwMW)M9yT0(4h1*U;vxWEQ~!XH%O7m+Q>X--Ia*7vdfqA*HcqV28!AaX8k=PmBU+a2jWg=)YueWCB{Q~Se{y%`jK~}-"
        b"C|`FR=oWWOxGwU!_;k7ufh63pM$0x1o!O9!g>60Dcv4kFZIj$)0oTyXq*DCm(a?zN0d|?Z<vyOhGo%2cJ&nB$(_>BJGkwh_03(|)8~a-"
        b"pv2qJ%s&HXxz(B(76ctz%%iL|ZbQh8}Sk+oQdzv}7qRigooopqXxg^ykpb=U;8Je*=zpuYhohR~-uaTSKx5IJWs4%fJr)G_Q5MjGWYEy"
        b"$>>FxxPM^}jYfQ`_HO7`n6puMfSs({QWMB?bJ8JRRh5f)5}i|1z548qefoY>;pu$F{SAPq7Ai<zjTgiKG>m4y2@`+-uUXUFyV{kmX7wz"
        b"Q+d7q1P7K>0Mie3J6QnaCV-Nb+3I`*?PZ5js=e`7I&vsV%bc5qdr8n>8_ObVI$`n=?-(u9SLr{#VESc6L!gU1k+^xXnZDk@$FA*9fEpO"
        b"iqYH5W++(Y<Ko3h#8AY51$Neg%kZ1n4UxiG$Lj!L@Y<A1^6k2B$(HNz0#0F?==QT2l`3`rQ@lpr%&=*8cZ^W^O1+-yK-MtJg2>U#_w}W"
        b")n(tNOw8H=MjfRD-@!x)Se-&NL76)wDy6E3d3?*Hf~`(3%kQeUg3}hnX3g*%tUMt;qq|{I4$?~I-5VqDB~xZaSa?rj<7S*pXN%xTm)Bi"
        b"cdx+7kB>zfdXh39B?>^nW!qvBL$IeUzuI<)355|r>bkh$RWq3+E4#5Ngv{oLS%&%6o32GS1!nxXZVU?<gIqyM%HFYsXWXob%Gmz`?t0j"
        b"1i9Rlu{JlcpGO28qGR}N9x1V@-QcC!;CzDYj`WrrVNEw@ngwG+OTNYsTapZdo{P$hTr!MCI<4@?Z_V3PJr&F{9kZ(L`Q^}c#o@VyT(*h"
        b"1qA=%fLmQpMo4_KVbtIi{7{j3xJJaPyOvCi(Ibi_=zxv1wO&#pcFE+0OP*W#NQ<wOZG{yHFr0GBxyURm>b8v60YmZ`-!Mrr1r{JTXe^%"
        b"MT&lIn#*bi}T@>vGpwHeric=((H!o^dQ&JQ8sl(gm;Zq;aW-9ftJDkLd-+~r>}Xu5=ol^xV>XdQV60#OV><ijrK^$yhb%VGucwEt2VbW"
        b"W=6zG-70>ADFbG$Ni1{dW7;Q&m3F4A%NSj66M#Yap>wq%&X=XZl-Y%%FgGh({zB;I`@Cc5TYyFq&|8HJzKSeTs+n^<Tw9f9(mJnT4K8!"
        b"rs|U2UC9!3tMLtxt(_cfe>o|+etJ}pA^DbM4&4C^}`fAtoB~2Y$3wuWs(p-$`BxN``b*6CLnYMp{nyu??%sbueJe;a@kDsSs8lwwFUdB"
        b"vkqhs^&J=fr*h6<peqOp<+$21|jGMHFocXK8yzCeJ>>KSTD5c0u=kgzI{oZTymBgw)Q*+q%N)&9K6h|oTRa<(-fb_SYcERGb9)TsP?0{"
        b"gkPka?4yoSytNC(0gEG9Bd6qvht>C(nEb9>EqI?m13yny&5fVl+@+_ATR^=lOqH0s0!7${NahOY3v<dMeO4#N?E*{BGzdDyfnX^)eOKH"
        b"PW1&SQ3e8!3RZ)U!?Veh9Pij#AI<GDLAGM`)uHOx*{Q5nZ*teb&ey7p2}N825Vz|ALGKz@%|>u#JAu~qmOV%B`fT(A|FY}hETr+T20&&"
        b"H>c`Pi|PykKx(b3E+P*U4i?w6Wo6Pz3Th$k3GovdI65l3jsrq^2S28vU<Nvo3*aMWJPf)cHXtWy*1$9BnWd5GvX&`AAlBp;0{7`mc6w("
        b"&`dxg7ylk8mq;pHnY0X3rk6w5ZOnn4fkAA$N=vxzvS?rq<?NI7sQ>Ebl@y8;?XVkQM?ssHdSZyDe49e~gM}@}vBiiZ)(uWfxpaCO)SY)"
        b"*iV)2nlqk+P-7D3KauSJ#!^C%idiwbI{j3pDE$#YW`lh1p<ef;8^e_LdY(}@OgM^B1TRbk4TkTBGpW`KlittzZ88X#vD7t{=9wRsj?0-"
        b"@C=aK@4CabYvr(_j>c&aDdvWT6!QScDOpXhQQM3=DZXKEUi3(vg(o6X}kDyRiIHMIdvbW!92Lc<Q@2l^pdXxIZ_j6SMgU7G1XStXU~=T"
        b"DMq4{o|!nY2Wj2$F?h9d~*np+p61ZiagS#kV4PmWR}!H7#-Y#iG+9nm7Ot#XM%X0(&;c{cpOxRPOQ=sv|x{Tj-a;A`iJ6j0uV{1vGa40"
        b"0;0?|q)9gfk_Nl{l5_1?pOC1hWsC5bpar?mSZ`e#XFHyysk@hbpI{`xj~}hW*4)t>meg;7j+)vbN@sN)i!ExWR^f${%wc6)7fv81C{&C"
        b"QQxUnlSk6~tB}OxySUBn^Y3+f^GzJS#nu95@J8AV}sO%+D@9a!!u2q|2b8)ATi_4XeLG*Y-a^6}?ntm>}Z`wVt`@h+G3+BeIZEN%-X?C"
        b"}}&CDQ~L12=ZWtlC@mSqN6Xb{u3n3-8JGjqE+Nq2IRgO|Q~^?uB=bMCFW_0{_YTiR={Ip>&j%rTbzZV-@=2b*3^uMgBDEtN+0M8t#p03"
        b"3xnf?OE|I>-xH;i5pV8zZ5Ht3?Lw65rz<CwA5t#oi%}Yncbx+MFPC)tcIUP)VtCTfITUaF37La=?>y-SaTNc}MD4&plBc(g#~PSC=XE@"
        b"Z{8~z^(;>@5wt|v&#;Y*B5Dw7B;#hs_O0CUa%}O=`6ni80o;Fh}E5=HKY=DZ5O$8jFVYc4C$6rxLM<h3}}6vtS6gCwJ3`w;$zKLSb78K"
        b"O)oz|wct0|CVj8N3S;2lKx1N>TJXFt+$*&&Vv*ayttrH_7oj=EvZR7&R#U`|#sO^hhpZAFrAn4O?YqNAhgFZCPXF*K-vHc)(fdMgWl7j"
        b"SrEd}~0|SQXW}Qb|VWgp3yzZIG@-34@>!Y{k59U>EZqK@M3+`)*<DE7}3POWP6(k=OZk)`O1uSXKoL$*fbvyMms))%Sid09ZA6{PL;p<"
        b"7kJ?mMF+)+a*2H)Hv$6v8BcrS;0LSt1C?=J4c&C*ow#PssYVqXJoTsQ-0`WG5SbZyz#tXg1e8laZL#X3f}T{UMN&Clcen!74;(RvBRQN"
        b"Z+DlwN!aE}56Q-dWjVa2DoB2kQf5R+`zfp;()bii9PNaI0J>u(4>nH9A-)OW(wh*id(jX=fEAC%j6G*!mywE@l_0Zj@CbsqZGUYf8tY#"
        b"hDF84y1=76OU(QnBol3My|Z5H=F7)$4<n1)7`Kp1&H^?(wDHHFWm4|zn+W<+XTbc)0Ec4X1>e+JiLDqv9({I3w`!tDmo{r?7+6C3PfPn"
        b"S~^k%+oBNXqk*dVrNfg40a_*ji~nO<-+^LF<{swtxK1fYry&civ$eFYhv9jhO>Lp9%(!6~sG(avwrsCQ@;qj^%9TSM1ake;dB%1}zQWt"
        b"kGrm;DH#q|}N*_46U;&*X2u`K8HI`SW^)5~nLI%>KCZk&spqSE%rlS77j8I^4T)4C_AzIe2P$$I(ny%XojP+2ajFM50OWQ@?=oNHMlTB"
        b"V+y>!#LuIXbO)bUXbKJ(U0?FebjAv@ex!}^(xXB|*pjei?%Ia-~??%9bD`FU>6sVc8&0Li+l-r<%d2adtkl+ugfZvL=MaWY4^P6Z_?FM"
        b")~P$)&#KDPjL2O*FltYZ_=4(-*Y*8Ni8dkr)^bjf*;4DOhbCG)k-7%%FWuO_>`nDQ+|E@I43_W}Ou%-L~zH;Z@|U>>jT<6SPq+Z$IQg_"
        b"J-L0tph7KWArF~z9>OS>W-^Pgf=2ixH-cWo4)<9q*zNK4rp0f8kj0K3R{=a)1tNt(+q7eH()5M6t|maG4#BkKlvc1%7T>Suj=7*LyY~D"
        b"Ltj$lbu*&C3SR4wrXJyknOC}~y&G6WqPKAUrL8*c_>&9;ioTuyc*(*xX<vQb{ljAFWFsM_=B@pS=i6dv=NEZ4@S*=};{`BAp^gI!D?Jm"
        b"sUV(5?ubu33iwyjxC6}jPGu6C#A9OaBdCrQhftG3YQMswoC)qw+ryX-0t>k=kLDh^u&%C3$%#{|N99*o?No8%RSBOE5eKaj4uv=uAJxz"
        b"WqQ(mX<pEFi(iP3k}QSIy)TQMeMPVqiAl=b=nN&h#H&aJ>8=l>f><FOrJ*aMCpVMSJ<=k9SdiWxyl#YHt1yc8n_$O+luvkVC&IwY-gRP"
        b"?HWUHC*#i4UvRW%X-c&^e_uF~ZRF$75Yj>kUO3smpzjrm4@JnKj%;eY6!viSc#pv`qah<GXQy-9;MhB#+f8Io-9~o_ZDK{$TA5y=q>Kq"
        b"I81l$jn$PvNdWTeSBxu<idJ&oIEyt^#IzWb!8X!3#=RQQ;UahVi2!kGSGfnvpaa9+e{b$jtaso(@U2)ROoYXG(2(3Q}yh8Pug;vst<n~"
        b"KwquAAm*FzMp(-;z;yG{z|3+vx@BdM);e1u%+<G5V(6l>yg5U1PF1@nUp%B^7*p_GI3hC1U4WFBQis7?OkdQzcDt~8Ga{`6_A=2db@`*"
        b"Qtm7TfD?(9vjppPiCL|oSVF^H+o+QXZcl$@2SM1a5jHgq@Kx{4X_2u=UI{0GG+6nZIH}#A)lFLUMx=Cf6TwFa7-o?(5B@<vHbu4fvSDK"
        b"VJ4`qT3k=R;^JTV2OkKi$~@epx-0>xn*u6Y@y3s-cc+C!-HEKxkabWR)QEU13v8#39RyojDqBE4yk<Ae*D8rqu@>+ExZ%l|aA58)}qJT"
        b"k9-KN<7C$R(72kxQsN@*m`q1ui;;pHoqwh-_Vyr%opc2BVam2MyMxmw?F_(H1?Uk|knZnTyidRWU2e>JX5#{fR5oFdJ@>4)r8F%^(%KW"
        b"9t#Gg&G#k3Vr+n>F_@r3uJ#kr}u<)OMVz82IK1>qoZTv#GVOKFSC)%n(S+0G>AoIa5e?jFKM1C*JyL|IQdd)%Yd*#H*G0MR;O5H+#G%D"
        b"LS-ttaK$#`GN;K6Q9QS*s?A=s7(JNonFXA_7?WQa>U9K+zzmu;usnO8gIh#G45LjvS8gh6HnvNKm=$I`JU1ucM;a=nmZo7=9ymA;OZFx"
        b"0S9Mrrd-<zac4CSibU@gRghn6=E^Xd5lsxs~aD)?{5Y?!=$|j!gyezC<PqT+Wj^1}FqCL~s@A|{IxEHVDKQt_9v+mN1&Va5?9BPD6hn?"
        b"@JWfEEVVHl$Z2^CA`=tJOY5u}|B(rI&OvqCAR6p@&u$!_B$la>=~E7qC&LcK(mRTW_gkB@8}%_Rd%T-CJQ6Xs4am@|vfag`z6a@WhTH!"
        b"oW9C{fROUcV!dYJB|U(YWFjH9wl~3p&4BH33>IipM1kdpk5bB4@squl6AEKK9UFjlNjmR?Y3Q+N<~dn5!a#Ye!j<F^gbcl7O~@>%zd`r"
        b"*xxpJCm%qn5imY+<c5ZZ2erik`_dd{IV6}IH$y!<R7x~Z!4!$>0ge%y>9sx2Z<K0cAjkx{Pn&4O(-?q{8jej40>jHb{e29%}uQc=*q=G"
        b"JVvNe@Y^RD#)YAIq*^XA8F&*+d(H3wwS%BB>uY5Wv5nh5?q)%-ZBP`&Qs>m_h*qgb;;M%AamKvt)|`>fdU7rTPU_7YZNW8k^#C21TI68"
        b"O6ck<EJ_(@=ASOz4+sHZNCG7sHWD>ZQl|&sYCW87Z#mvOW7LF()g^)d3#7O9^PzxpDFPo!O+>rS!dOWUhB`mePN24^pc=bfu6um%;GvG"
        b"6UH;)TOc#7v~W!)yd_K|h^>Gz?s#YW3_F?_QvT{mL~mL_{eixbN|!UcnPyqmV7ry4zDk}e%UcT*a?rp;05RHxP@sNe80$Xn*aKG-x)26"
        b"t*u>vjD81L(G&bi}mG<m8@%8y%pv5w(23wqt+?**QB7G?fvvFOu?D$+Ol~d*a@;svMheidJxIN}G{cC%aeqmxLg&FgmtEUF^h-144>!X"
        b"=Fm6Md?Lk*K!9|Gil&E-CbhRI+E5staj9TjJ&mtDM|Z2v8IP^SFL)7HcfThy#wg9w5|G-(3{J!1tIlYKA3Vh=g^D+b573SvKbJfb^fw6"
        b"FS##ZZP;OMANdtY*~j^1=axZs;swy#Gg(*L-B(gmT;JbSRGOL5P(3x!nVvNbDU6G4L`*E8XR^~`;!)$!f;X=ho2n9`L9>IYVWDH(C0Ix"
        b"P^Ji3Eb7f*w_$zSA-15^GqZlb%#;4>Ve|Xd)ui(6lNQ!(CV$4aVeUE=E7{Zwh<g(m$v*J(e?<D%xa*G(CV96sLfMA$PLgM%<M6GUUp?#"
        b"F6(bo`!E;nYety;}>8a!k3qK(Z#$Wkjp<=}Wx>!rpm{J8k=s1scUUT(1~OV-%F?E}*>Xl_DsaoJ_799S(@B+;4^_jhWu{jB5@^ZC_mLb"
        b"r7C_HD4vnp3n_5h2g&hwcJI4v9-vvT;0>!bTajs=Ms`AazXM-5GFbRt1*&y4vyGo&{&a&YD){uh}aBO3jeoiIc{~byxBB{;>`!CHOK~B"
        b"d04_eNCpx?8}X%1DHGG=xlyVe^JE5f+XI!t7?=mzS-ChPq<m00^?&3&l%~P*WyIan=oLid2xEFTr|+KES^EPR^%Fm5?Wi?V5Mo+kmpOz"
        b"kyf>v=_{CguYWE@58p|OL|BjovH*C9k-80dcJWa<Sao59^|T|HmMDL@Hyq78*#Zg9+^^<~`qOKgR&A5o@R$(PKJ-SB@MPgU6no6N-sET"
        b"BK6PdE6|Wrt(^Cxk%%n_CV@egQWvi`kc0$stwAk7GOKYoh_c_gBRt49^1C0lVoW<q_eD@f<%()RT)gSGvMd+5ROYTBBEH|%f(?4G~>N?"
        b"&t=3ifEgwWQU!HRe9d0=XC0Vrkb#8<o9={DS)6CgNk(#nUsw$w^Yc48qPV94l9i&RcynXM8<V0nf;J8iQ0gL7i#E_#VGh4-x*ckFuugQ"
        b"p@@TPtR9lIz``-(TxLIWss~u7&EMs;z^{iDS=s`+6T?f!BO>qjy%^t!Rc3Maa#gi$nM2?Z!BjSjex|y?g8GZ7R+z&j8+Qu^lA^=`~rD2"
        b"Q?PbL&-!ODXVD7MPdjzE<7i%xiXp4F*px~<tL4%G*z)9$!HW_eqT6IQVSxY#u{0Om$HG*gt=@pj~bo^F+~@Kyka(tORJyojq&|q{;aNm"
        b"!ng2ZHYU9^R9WPG{IuR8Vbn|*1i?Q>5qqjWt0%U5|1~f^vApy^D_$I%l#1vJCiCc2m(XaD`2$o&XAf@LVD0q<SLC~UC<?QFWTwx%s<-X"
        b"z1B$cr4l=8u4(?goKG5~sv9qw#3qhmu7Mc6Dmc-5}D~BGg=ef7Qm)aA@K-2Kt-3?y_%CAVSY5xcz7JT3&9c`v;xB$Ws2Rl5EVYjrlDF&"
        b"NaczBt-+}Z>~Guvfz;2cYC1+)<~AYEmc6K9ib$mC!iB)eg)Qj%cmrymBwXChKMBC|>l@<-y=>yL;=ahSiaigvyKB4qkFGs>PChbwuBdU"
        b"HjpE4VTExEmtn^S$0>#O24>M;W)T9aE3V|9_2{$#(Ey>QuqM8Z(rK&P-Y~xsduQygKAxof&QiFD88<G`qj(=?i|?<C=eUX5@>nhx;;6&"
        b"lG~<tml6;W|R$ae_EO=1+bkaRi?QFz_((U^X06ew&C^)HX&E~Kw{wJ5oHe?hJ4cqoSPyinUf-ohyoP2B^9Ue^L$YjSTi}IusV>K_HwW@"
        b"8Z_!v?pXP|ubP5$MHFZ{x+Xj%CSkAZ$#$qsHI~gdU7hs^o;IFk>=zHj)>2<UUWYwCF`ReDKcjySjG`!G_woI{DC??O;Ezmj72Tv-!J-l"
        b"}iIsCqbv;BVP^wz$Fw3Tl!#QBKs~(2z1*umEmfU5xLF$}N8A@iQ2H*|t8f%`g&of_5OVc}o68}t8WLXjuW7FoZw>3t4MTqp(emcIy9;4"
        b"gviDzF$tR=oIxc}sFqn)I&E^-~Gn^MmmuPs%wOB#4R3Mxc3QB#~{%d|G~<<Q;*b@rq^!x9%Cgaw)enj%o&qC*xtm9Xkhe*@Q=!PQ~SfO"
        b"BVeB(Z;~aP74;d^%=(4@LCll<8b)NzYqW))6m`O(zip%lj;BLCCYvnbRZ5R!1}ez|M~lQ1_)1uCq?cCUwae^`o_tQWHmBLhf#;F^@rv#"
        b"ojChH`79C6!$<qzVYk~gVM^|EQ*V7g88YvppC7GSa)?ox=j_}>)~$>n!#a(+Y5b(`|Ga{Cu2nR@Sxg-7~T=2;U8Q^k903iTNVo<=pFrg"
        b"XD4gG)HIDgIU|-VGbTi{eNuyQi8<b@7n<hWGS6ZYYpkbV*X(Ls@tW5+@bZO$3U>FXQ`_KM+q3}Xd;5xcD!Rx~$XTuLYSC=@al2&)R>5("
        b"`Nr93;8BEV?4cd3qbzFE_=g3hdKYu%L7MpcQP9@qfZN;ZCajGg{W|lrM$3V+kn1k|Gywq0FY*n<e$}#rJd5L8`Z!K5ZUglsARc#RRSIs"
        b"%_qvI53vI>dV<O~N34#8sLNovxx>Bd#Pb*t_ughd`i(N4M8wEo1v^;;1sA{x{*we7AcGM;_Xpwd6Tyn1!V8;OC2FYosyeECQY1!fqtQs"
        b"x|eP$FZQ@EDp=ZWgoKz4JpJq@m5CSoU#5h^ozDLWg_9>aSMnm$s(4MZ$w(6qZ=C9<aIgw^dUmy2ZmxG%u@j<+OIBH9NSrw__(|lsZo;k"
        b"JOXeGtffZ06)H^uImDT?BWtCR*%WxLPvV+`Gh9%L0MM9n4@9DQl=3<WRRJVEYY%Oez?QkZkFr4?3!xC23Ck7tXo{ZT7_=2m{U^Pxj#az"
        b"TUqk2S&R0zoJvUMftH)qHC=y#%U%o&ZrgTAtI!PK_)z5loyPGr@eNbmu=9n{1T=XE+;$Wc#HLpjp4k)MgsFk$$p?F33Ee1KoR*pxy#}v"
        b"vqHkfwEc1<f^gYb2{*~@o3)Mf?DBpH(>IPUxKvz@1x--`>O4)EJj>`|VW$0%1MJHU4TOZu5$g`cS<8cR0vJ#emnRBiwXc^?7ZuaVuEBU"
        b"LZ;1oObs&H+8L^baqrJmg;fq*vF@O(MD9ZP7HRUnBYxtub2i>0!Il!wbvaFgNIs-b+8xp|G8GOA1h+c2xVNZ5J-qBE5;7S(iYPaISoMF"
        b"c?`{0FZ~=n1|n`f&U{7CI6dH_>lz)gjr;)4)AS6~sK5gLL18-YiUn9lUrNzct`IYxu(WF=GkSI@nT%E{8Yg4CKOQz)clN{mIjLAZTJ^<"
        b"U(b{R9{LqH35>}7T)kOYBHpkQq?|`%8t(pD`geDsDCx_B$_;ojC<VkCX<O+Nt=BxECC81)saHSpE5dPl;3@?=oZMU(`7{l)U($=#OiDQ"
        b"lu-<fj!_qY@h-v2V)ukr(<5Bs>n5F!1~sKuq+f1y@yM%F_O&vDs!!~0qT$xzq;hU>cY4oe^yD??OZp2oa+MV$^nGICPT-g`<2^BLrdT^"
        b"$QY)p&2LttKIYkOA<CL&{l<q&DWk+3DqN`A?k#)r}NobfHoG}bccHgJe@vf=GF_DngIlZtlD%R<1={=~L8Gx!aNP3+(7o($EBY-$4vvt"
        b"N&cb{~1ZKR%wP}}*)k|5b*>R+F0knLc1b8IRWv?@@{Yxiz%kih1Fy+(YR{BRg{WKC82*+tx~%3M$z@gO!Pr3pRngKx$~TY$C)YW(mYE~"
        b"{nOdHNr^f{f%5H~~|YFHAu(o0GtiA{-G`kcwbMX*v_d5ltZV%TX<9Fztb}#Fo733U?-ixO9%jZ1j_{^q3;DJG2HeD-C<`l+(STkAJ+rY"
        b"4<e5W@HV#F8+R;R{M;yRXX$hP0tUHj^b<&j>hU?4v#pma%%W&5*CltI+Oy}2AMU|p__BtF~Is}je>H-MBxUjJ+=C+HQUPU@u3_-Ep5MI"
        b"l%PAk+jXOclhuPZD^z%0d^sb_TF88d$S&HU`v&SyyIPH~o8W%N*o8$@1$tjNeJ72NOJCeQ^B3GE^nU`ln0bPF=>GY5m4;7pvWMr|wE~w"
        b"zN#0;#kvjJ*VBZ{ES5)6WzhlIM)+4rR)>drCGlz2ORcT2Z!;9J;D6Tc&?w>DgwL-2hr)3LS?=p9M*;S`?^v?bw;|;WBKRB9kA+o%$1l>"
        b"&)O5+!I<Ieo)x1S2?O~4qndvRfu(zPNIHjsf%oWWRc5{UIAR2_W8=MTWlI=+`!+X0q9cd>i>L6COIW8u~85Fp5$?8Nio3+eK~<*HjVp0"
        b"Ld=wN{_yCe3HH-^J6y-wj<Ix+Y{>>i28Or#+mol1xOz+c+COuZ{lZ^QQB~^~vNH%m-k~sgTncJChFAGF>TS_S?6mOS|r?i9Qv}wk5gTo"
        b"4#&d^nB?ZpHVk$TG<!ko6q|{F2KCM_slkqZJcW?pP+Egfavz8-wysl^_9(m8oK}eY#oCB2sV$llxzPi{F(bUyY;U*hyPYV`H$0jy#GV#"
        b"+F)01!mp;p%B=sV4WNzzl+gtNS-XPk=4%#7x-O@1M9p(FbP|_b`n7tjNM+})j-%Y`@H)b>VGlMjY*UJZoZXJv4bT2O7@9*fp7i8SS_6t"
        b"9(2j(?d2n2Vgm_PTlkmxj*(SO_&vG%f-6%i8BuH83hg)T(ebr|XzO1?S{HDtkV03{xwkQ&IE{VrYUB(rOdAZKeJrVHN0~V<-NQ3q08z}"
        b"pedvNQjOhDc}fYQB<y|}zG-R0Cp?wT$CP)<7E;g4J~nmpxwIVlD2r?u<JNAK*{3Suhw47+{zA*q7NYep6JyN@@b(r$iqM9yeFeo0gkqE"
        b"Fv~B7nuQ1(9%+y0k(u8pOD+Wk63hd3~Ld@e!I%;Hmec%oC*TojNI2>)ztiy92wE9TwP0E%CHR26YW@YL0n(!Lum_vZmL1O~|<cL!288a"
        b"`h2t=!(04zM5M--FM4uFNG&1+uqGLzE8|vcO0q|mw9EF1kPPb{{vI;{@%|&+<R;pfl=Afl9!V_LWDCPHsPB^Nnl(giS;jcWz2)Ua+3k1"
        b"AAQLtO9l(mbkOQ(<Ac5OT!_0dn<E`_d7hxtizqRs8f_@VJKG)h^hNyR4SGiGdPCNLta$vj)4cgTS5y1UM=hP{dHw_KK}MN7NZ_$`>N$*"
        b"_uVM`m{aTM^*5_?A1O!SqdYE~*M`}OVpBV@mT}KE7u!}{$Wn7bQZ>n3X`lnZqP0pRW7Wv9mM{&tW&Cm2Nl%IYqT|4QkoO)+&-gXpS%D!"
        b"fxgteb5aG8Y=TESnbfBEh7_x1M=TOnC_-+*DxJYh(M=dwHIlq|IagXAfgHTGF&`}&}!T5e<T*Jg?~Ty2O$w3b+Cm8}-j52iN-N2IFsR("
        b"HYWfF&a+Ez#|#(Xba&$K<WbtIT|$#S>E+FsH`e?MeF2^~)pCCs}W=DRGmiyzPpVcm7?|N;AY8`ua><8wK=G#(O8I{Dy_eK0%`zz6eY;Y"
        b"5L1}_7xRuDNoxxT|VH*%?}D~x@BiYO3O@g0eV%Lsu#HeIXkq<HEUsOROD>h;BJz^t%w${bGQ9R^rEUgaC)2N<*T`v2+Z-Ahiu&7Bz8;o"
        b"L*-kC#Tf{O@8m4D9rV=vI^+pJo0{yAEYqiZC!}JAX=$c!yg_C*GDW`G#r{T%e9YkYvV>*b+j9#8O>k>@piAM=?`*M0SMrYY@y)qZbVbn"
        b"CxvO+<7U)inIQ2LnB{}D^r80GXb<a*2EJU4dz+9@jLv7j>7krTf6^ukh?yptd7PX!^2+?GqRYFJ4l(#VkrMB6Yc3A~xj%m*=+q709<&H"
        b"f35Nm5AC)slTAjjnFP;9Tyrwp^tF7DG%0pg?CwR4(^QeF~Z*eK42wNDR%?rEUvUHAK|U!(7F)5&Mzs}b%mP0;W^hpZ;h9wyS)do|*3U$"
        b"Q;#LjN({^_$uVv~eHkdz^={gQ~2h0yEFfRoapF1xMZ>UcpMPv^ikljgF=yIXY!-GvCS_iL6=&L7j<>C%6cdMRuAxFdIc$D`0HB%;p^<5"
        b"+LEOhEX#)BziUNPWrZ=f7bbGMtxLB-;RHBUzXffzi`(FW5!GZO(^B@VfwrO>*C#~+ZM+ET)Y(2L$<{UA1+=hLKM}B`GX?-zz`lx6aP0w"
        b"xGOv%WbO}!up}M*KNMjHB&_@Ci&>33{&7ZZRs+5G^}zSz(lxHJ_Sxz>)nhMJ&-DE8{LLd8FzZqbD4BD+Xtz_&U^T1u26r545BnP5B73k"
        b"7*w<{|Twyq^_8;e`E2Ojo->tU)vMhJ&r#9}Fp-S7-UkH7968Pa;f6nsHx{IdIo9%zC;wAq+ISjV;!t(!v*m!sJRUAl4S^C>2sQ&yn&;|"
        b"lokocecfA5)yv@~E-fq5OC!yDxK33F_|9;4Cv0tU6fd&qi_PY)UoJV&a10R8q4`SjJ}0k>)I_D*?&Sos;tK$2Ult4`K--}O(suFXGv{Z"
        b"Y{(EH3F7`76DKa{7LK=c=@_&-vw>rFp98FY@32_OF$&!c1BL<m|(LTv9i-^MCn#Ut7~8Qu@@AjA6Ej7pLXcUQ>`6m=N{NEZ9~R<9_4*9"
        b";;v2J-cRar1l()DSf+!u8V<l_DWO3`k`a)a&(7M=2ew<p6Tz<^>3Rwxp3fUBd_Ah3ERe>=D*89d2nj-ZC!z`<<sCtF0>MyEI3Ztye@Q|"
        b"Y`wn$0kg~p2_lxfc@WQTQOW4`nQ{lFm7`SOzigY-?b@VmIdc_dZT&-)8m?!Guw%{J?%R;;p69^NmfNe6wN2jPd>(jj^75h=wr(LNr8J&"
        b"ii9bLQ?~w%{-;yqIKN8DN?fLZadSb1?d_same2x;m%l=kfn9z~t2PT#z;>B@`bwMgx?iEtawzc&!Sr5&$vbsUBA2*)JyGI))jX^qaw0S"
        b"y3cD%jos#m~q0mC6oaQk5R+4qj*{ITw*POuW{A34z9^z+Z(e*tah%rJk>B{sR5YaxF|{kHGBE>r0SvJ<hNKkzP+TJpZ`B+r)rn!o}y^L"
        b"Q?2&`aRm$9x@ItLJ-E`+naL>;C8s0r#HrKyZk@`Qzw=uA^P!!0ol-Eds#)h-5q*{qgF~biecJ&h*n4`OhsY4@dv|{n4MSz1zMl?W=TrH"
        b"GiIJF8Yh?ufGX1P!+ZJasU44Pv8IB#roE_eCnrk0B9Q~VJR!+)cc!HCXVQF3l+$+mRz9$LlF2nMl18+i#g57MiJjXIA4YG=8qkMVJW($"
        b"q$b{hDG({vB971no%q!8eNZAa%CmeI@s``T7c^^*@1c$)t?PEzJ@77iZXzK&{06e~iWb88s{XdxaB`1!T$bzi|0~}cjAC5(L%#Q#d|i?"
        b"e-MGL*Yv}Zow#_>e^$+=;zZF2ycj0v>#7WC3Oy(NaZ1((-?mKE3Q`ZD=j`aqb+w0s=AIU*O+^fd>d|z{mgybbnGw0v+CEF6;KV<u+GS#"
        b"Ib0mHe=FHgAuWUaG<^f_C(9Mi^-4z)8C_6mH<gTFFT>8KoLNjCE4|Jz@=L$wLd$FjvIDTJfdq}xca3t`?WP@_&$M>x%}w^5=);teerk@"
        b"&fAyW0H{eU=8A>C~8-?xJzrFVI)Z*9XE+;YH~Kq>%HSKuyB*J5S8FC%_;F&&JGa)Z8|nmN4XLcdHQhwXKVY9Nyizhw#2CLCN-B2dT!1W"
        b"nC6ul==<(3MO!VwN;ymnj>dGMjRhM1P-!{*F}t#_h<6iPj%4E&bU}gHtt(t`k_5|^VJmpnf^`)o2ftj`4<pcme#fL`b|R2(Jgg!^~+xX"
        b"DsB{@ER2i^R>;~#ENYyu(FsY;j-_EWPw$v;)ryeBwa%L5A(g$$%{8p9PqvF8)r37-sSVSu40<+<oZbC4#FV6N9$a!_4bT;vJv&~|;DM>"
        b"0eSBI4Z7r52O()}F7m3+^%XW^Ov2}Fl>upFuC!Dd&=efXgvuHp#O%s>5n9wsu$!zPOnO+gh4YbW!Dy5jRRYu;S;bG3-ZpE+pW%)x#%#<"
        b"5A;yNj^0J*+zn?D{-m4k0tzNpXlpgQ8JW8)L-<Yl6r@OCd6tM~%azw)y0zp~R`Vm3eCg@mInzcuwcpg%rYN(h}IuI!Ege3Di`=IH>phB"
        b"Cs{dsbYyEj5)x^cqmxqnkn};iOZwfc5Pd*{8K*8}r9q4$<&Ujk0cW*MHVwI=WpSXLaLCuZJM^5^?<p<lecWH~?LGYd);LTKm|OH8;_~e"
        b"4mN2NwV8vMHgT8?=pgN#3#_Q<>2zi!qs<;0I3Z-%qu6hb6bZ-%33fLoLmA@iMvm@gL#$g<atF04BV7t$sa|hRI%jbNIc4HeZc#a)QEzC"
        b"s4<_+&qSDB2IjI8Af0?~cmp*pI;60FSNh60&e*Ho@x*5do`lVocD<-y*jB})hZa3H^qouGPcJ5F;`Zs80C@!aFUmGgJ=#G8Gz%)!ACzr"
        b"^qsG>$Tnut*hsPf{+t&H6z>uPDX@?DQP3YG|e&jC3(p|remoGzej@;`kL;K!jZuJ9Y+dSBC*aJh%(PSxk8)wO>o_%8*^Q3f2l2*0pJx3"
        b"paP4LE~{9gL(X%x`L{$ml7(~2c1{<W0ERkqk3HsEn2o+=q`zc0A0%_$p6qiQmk?}%K7ZDJm_lcF?<&Zg6`2+ANxu(fvb$G-7dbQk{kl`"
        b"EWuPS9?Thfo{e-DLyk>8lT`N|4a^bKT6hVLR>@@}~pw7e~6s6AM56Z;-Xf*L0C|&dz&~wZwC{h<enTXdJ7u*Kt>u-Rm6&!o*&8t=Og<4"
        b"sxKo8$BM_J`FipW1K&MSnC54Mea_{Q12!id~obN1vOOD+ow$U(u@1=T@IHXWhW)~VOWWWTaD*uzPtnmV*0XVuFMP=J4XTPs;O(Nc4fg}"
        b"?p~`KUlg7Mi}mZ4p8CLP&5~%M<oJDtu4v=vtijq_TK!>JJn7GT_e){=dF-b4t`S1{XzM!^WFdZ~Nv6_#-{NrpD7g4Uj)87{ZF-yi8ue$"
        b"s#@>GrU-eIVv~>FKZ$?tRpa0M0Z$E=ze+wmbY(F%yabq21-UxLZ$tCd>*oBGCc8;8=6m*$}7prCL$u?uRieN?nuA!wGsiA~rX;n}4R5|"
        b"C}E49S|%(A{z0&y^{9!({v*WWUYuPX`)p~>sngF3KXOiS`HytbUgRc%G#T7BPKO2SMtENep)nTt-{jHgFD3~P7~)0z=7f2g7i*^-N+2r"
        b"v&F7PyL-+&oGJ2!rbUDsT!a2^Kllv@ma7;cD(HKXf9<7S$O6<&3|?FE(n0t7(PyV0Cmtc=kXS`&GyqL^(0{WT_!tR}|wo5bXyJYvRK~*"
        b"Rx)*y8E9#E>#@)Co^JaE%ksA2ds2Zf};i#N+6`J2FwfkPSMdApIp6WIbQT1io0}g$4NCKy!8`n$-&Yc)+f2`F0LhNf0`&oo^Ej8*@pLT"
        b"GMC$bmU^>(tm`2_G`~+G&NAL_W)}^$eYIb6_P)f?WPhph)c*#J@0|w~s$<hXoKOAp+g5AB6$T)11w8%`5zrZj4SLRfm4OZV10*fG-Ml6"
        b"|J~<lk9nO<A$aM?rv|9A;J^t<h=Y88jQ4iK2HqNXcFii2>xBXvkzm}kiM?F8IYpJU9&5xyRwqJ{8ZzPPr?`3rUW1#M*zl~+OAyut^Exh"
        b"=&uvPG9Wx749@}JlBKXw8C_poN_VOlf&Fs&(wLd--gJn(22k)Q_}?QD2R^%9@=Ft2$a(hB|<*37+FR)#&UQ8lW8@8cnp4_w*|)U#sEAL"
        b"AO@clcVX!nQKe5cj82d#{$-iOqCy$K~~b5_*r2G9Lt{o23%kz>JM<El0P=7=w0s>uklwdalA@X=7p@WbghEy>lw7+P898L-}WBe9F5!_"
        b"_1pnp%Ont{?&8#@Pq7~D9ZHn+nr_i#ZO0t)i8BL+J}ypiNR<N_A5xZ^lEDNlF)A~`u(FP{r1P2rkKOuzJ-KqP_*8@{>jFHsiwuU=INz!"
        b"^a32n7vwEh%(U=xR|*DIDe6>ZGObcrINM6)VKiwumMC+iHCl9!BPSF|b8Xsm%8)IF>v`n{zch)9BN#eFhBp-7ZjY5Gl81e-SD$j8gakp"
        b"ZwP)eR1lbRpfeq*5`#=K-SI9Vl(QNAEj~Ga+s5Q$vLeC3gJ2r?Xr&VXxfUZD<JmyxP4_9u!Cw$2NSSa?}j<nR8_KHvMIH^MydB4p6x>Z"
        b"#B=ajTVpJd@qGgjW!X3zcY^S5F)Ch9Ud{U3Gz#2;+G_5NFAbobYBsk&@2C!;m#@4q`(UjX;4lBL?4b9vZIwZgl<tKr-@@p6psKzn<=!{"
        b"Gkpn5PdN`rpcQ$e*u%+~)nY-A<c1YP%aI1ip6YTcuwv|Mr)yis?#zdCPw;zq1_=ek%)N(Wt)@n+>0<E`I+n$rL;<ck@341Mh!nI>}%9M"
        b"~?OXUG4lou#rZ@r{9dEb6|0KNh+2s(5z;QOhl*JR!wWciE+7*L75y|57>=|M+b_P-mac*CV6Uf!+*Tr=jb$C-&`qyhWeAeY22odMY_H0"
        b"M>+K$KYeJdgTqvUGU(~<#oH}!$H2(U`_F75IJY*Z$))@Gr>~ImJdm1yclKp_=R7+fiT(!Yy2pC}>cq-IU9CRQ+h>?utQQ7Lio1?${0;r"
        b"a)zYOY(Mje}Mv?D*BV=IBbeeUzTs<v*_aQDlwh-Fn{dGP241H(*7*Cs#93X!AbIhC0wAV0D^Z7=?w@(G0e;c&C{Vj|>D@FZtOz`jfRne"
        b"i(!SKXX?X#B8l#B3x{0>klX3>gpfxIpTOjgS%&bGE;ln6G@7D;0xU8`FL`}ryALdyR*j$I;lcXS4~Pc9w$x=$ZISIKy_f1c<WMlK@=^)"
        b";2pSAm`PU!1z?-+nFry+qE<FX%1$xAw`QhKfSk{PoehA9wwwf64pBrTzDe|M+KWx`LD0*O<}<;5zO@edibzsP0-=sTmjOOS)@y!bQVGX"
        b"|dLumFcMy^+1-4?nz%ZUy~76zq1V$o8q^6mqC8l6nS?fA(mJ424-$RO4Q)MY5LhoSRZXKaT7tBevLhMhR48jxP?JW<MX8Ued+Dne$|VJ"
        b"v<v#p@w2Lpkh{<s&V8UKl(!Dex8LIlOa&gE(~M;1B@fP3GGO4OrjCb&K+!C{>K-@<BO0-(QK*8K1GE|SNJ91sA{?Sog)~H`y&^uyY%Iq"
        b"ExUj5gn^pOuwAvn1|2ULnNq-vmrl^aR`FynRd%;pbQS!(?6*Sj4$aSy3i`72MU;{l<y-T%q(|ya`_5CHqGc~lXhSHUR%%Y6hYPt~8IGN"
        b"RnPLC^$olws)5F%)HlO}#J4Hffdyx=un>|lam+NuP5^J17Y8j~8@G4?$F*}^<nqDzFYvDU*YT`j9GfT&ltp_GlMqsT|pydQFs^aq5p2&"
        b"r4Je^}AVez<r8EY;ke3(fW@nCfN?XWzR!=)A$V$Qk86?E&|8=Ni-M_-USAG2=g!>E4#*Uj59QZrlEGsFL<qJ0b5VaMusd`Kp&rU4HpnJ"
        b"HKix`7eFL`O9D%@ju@kHwC}JQj-2|nEWj1z4#r06#Q4gW@F-iL}EeErT3}7oB(Z@x$^d*KSmhCW%KvxmEMw*j3vMs4;__<o$C=HkqNu6"
        b"sYL(UxyHR@=}6)~tSg{{`iDMd$n0n~yYY!6y(q>>cA*V5p$^DH6I0`kpLv`SD=p4?J+{XAzQITvSgl=uM)BB7SJXW}JfD8^XanH3sWn6"
        b"MoN~O%(@OAS2IpFoWp4I<?t!lvT>+nUDfV($hquXZoAO}(0VjB7S6+E@m!xGL{S0kvPx%@N>d)WNIT8cc(?r>~pWa0vtA-hn?1tmN@e-"
        b"o?{+_CTxqU?nxBoa*5d6n4QtV$lLf&VU#@F)^^sxUrx$FhzW?39Io;$--Y1CStl7V)4-1F0e13Ir$!Qa{4ruP#tQ$B}&Z%f|NdLg(x@1"
        b"qSh6Wb>J`<r&d)tT(W$M-;QMOD-Ca69RsvV0?OeQKLP7(cy}e(h;o`Sx?cQc)SQ7+ZK)eY1WNB!9Nv<&T?6ev$l?-jF7Q0}3W%#wn*yt"
        b"5`~zW83Ybsi)ZXt$yjwuIFNQSu@$k*|eQs?n$oZydRsEwCIW6`{X{*_~FwvcONhQ>}wwU1-jUyYZ-@~Hmt*2-&=0Jlpp;14Kn}dGM)(I"
        b"|65xHsCxliug^XiTYFb({_!@q@@vj-e?Jsv4e<&80O$;voMw~S70V9mv}AolxwJWDajr4N$NeWN*5c{p*6KjtjQPlQD|*}1%s#tQPs}d"
        b"#9&QJ3OpRza{Il>2jPtH+?)*n+&%t<$<~l%a*ctp}EQf$S-&$9G0lnw`lyiaa{<VHAy8@%7?C)Nc`aiZAyjfp=PXKs8&(g$V@1$6?+;C"
        b"r>_L&-uaG{iLo^I;*`^pS53yhH$SZSUqAK1;^@#b6g@`WICuOg*oHn{)|P|vncJ+{@<am9X)j&)x7(AAxzqz#^I32w)d*6as2Ze?`$1s"
        b"hycrG1;;_VN`uCSv^%KZ-eaTy9=>ec&eosM^kwx~`g$2WhEpTm~eI&`?wz*E33tozI4*$2T$=^f!fLq~6z{m;@FqElkoRm64y1Bl-&1i"
        b"J@Tev+!uR-1s83+0;SdJgUM@n3E!&_UF7(81jDz5tT(*9(!6+yhtupS^3@Yq!0gO!1{gOOSfM5r%3-s@+L6aO&sf~Be8nx$>Z$W5_v-("
        b"g;QEQp~$Rhv_NFserkp?tEg+z8fUKVgf{V1+5Ulr*mPUGbgD4mdvl*$)F!??0fCNLe7zmK|8>&^J6mA5HxZ?AJZ}-Kh8sf%qnE0l9qp#"
        b"R5YOZ!l^t&$<~t+Sv^Y;|$D=&}+cA$EK@qAMh)!Y+j#*MHuI(bRN=GG`8Fdi0p_?qt8WR;6<Dm8WSWdRAhvH5*#gBX5z+9k)LOJ(!f;p"
        b"y_s$2JlrA>h08*7Qr6^$02Gc?@yte`J?VRP?=HZ^B5scbl6-`cL+^*60P;)hgiJ$>c)L73kk1z_fe@a@d`VHQ$e%_ejxu(BF!34)^}S{"
        b"{@wZKYBbH<%S*knDAtoe*;oZZ%t?<~cHU_v)d3a{O9c7sxcapP+HlWBKbaaRc~l=QN#i@FuL=mpC?i?lNv@3&UU24h8qgXRtBp<bt|=E"
        b"xLLBBCV<?!h1UoG&I7R;JLkJdCkdv`8ng|DJ}hx6G>wQsTEOV(g1N1+#2zcl2(`)&8mFG=1ieOsBKTeLFq9?+)znEmGmiddSOuZ_(ePK"
        b"!RW0%EV~C<{7kNkNBkhxFU~yTe`k1Jhe1OAr0C9iGir>pY3-ugQU^n@l&PE@GC6_9aVlk^Y-IsxdRPW-)|cn%`b0|xK?S^JD$nEYPuAv"
        b"$jmwqZ{MPA|E&k?!E6Efof%!BARW$H+YTHcI@dlcA<TU#uq&p8yd<0#665S4(eRX)XP96&kUhZ1Bj*#&5(;`{Slj?-)P!$6S?Rk2TeK&"
        b"eRS_3c&=G>4&iD$LTovL~E@Fvn;?NZAKTbvH;#%Ybst=UGD5V>bkRPD(~@%mk<)w82LXOMVV@9H`;k0nKKA-J_4cj?}XY@OwO2ATiUY<"
        b")cRHtwkFix{+bxk~eW82weBF!*z<c}75irQiJda|8IzVc6CFFCV)TxesdQv|&0PIkSRY?)bxWe54vBs$r^^2uf2YPEcDa*03OEqH$5-="
        b"&BplN}znOh3zEe80-s!^7?5{w+?1)myRX7IJvwOFWH9HyHlsAZ89Icp(k%VG76EzjZP~84NS&RTFdeqU#0hk#`aIVeg^c^_12cu_Z62m"
        b"Ok~#dXG|7Bvbr1Ns=FuyQ?cpU&_Zf_)0<Ajc+B)`G&^kplmH7W;54J2kA+6hR4qPB90aF|!zEn!i~JU8$D>!HPxVnrOA+KBW-EC)7(+-"
        b"(nNg;DoY!hXe)sYTF7kU9se-@k9{N+VmL;F_n4Q4rSQlx$n_S20q0~>XOKW8%4ZTzjWKy0b&1@_-bD@0;3RCu!B_lo#*2GixgBE?pBCE"
        b"G%Iw97d4u1nyHGBABl1|$|;!^e2X24K5^Ew<Cvz=3>wr?c02%e*YX)na?2=p>y=kOrp*{nXa;3#@zfBn(pj#SYZv1g)tVZ3XRIwt4@>M"
        b"2Y7Q58yEw=&5iD{;%Psa~tbQrjWqLKUPw^T;#}Wb@W&JrE>V&M^^1+3p#v&rV+}tximkt?IJcjcgY|93LF^m#l|pIuMMlu+2Dqo8-;&d"
        b"o;5R$fx@mbjQp9Q>kc{u~ca1Y>R8lUM^L;+1rDyJ56(&73a1xPp*cxD{13gU@j}qHt@@NA9CPU@1FK5xxI?}@zanvA3Sxs^nQIl>08Ra"
        b"?;2*&eMU?cAR`m|c)$EQociuWv<UjT7IAPxi1L5=E425|dUIj*L}MBto$jYuX9i^SW(k@hx3$c!S;`f5=3wi(xM{9p^{CA3$W?B%u`rd"
        b"#BK%=qFy{vD+%&09?w`wE9?HK3A6(B1lTrc?#tcg^^%UZ*5m^wK$Qe%kd<EM7*cU<AK8sp$`|lRNPC_+>)nC#&!VNFE360U;u$LbI3T}"
        b"bAGP)=dlEq5~lMxsrNz9$g{(#;$A{g%?T7puncW+;}OXJsebWf~W4+t_;-LPlp;!=w|r}KK&pocY+w)!ji_K<u2tR43Lo#u{FeYDQ)ZM"
        b"e4Q=H*PmAs@CBr{Fdh2LBfE;}>;4^Yih>O(}@e==hidNC#-sR!P5XdCDSQn_RN>$<3nG=847iBYSU?DM(ic4;RLdHyAgLik`-R@nEI=S"
        b"~+vVq~4Bge)2o_8w`crvsY!n$G4}d0v6@-=+++E_w`ag=c<Q)NKX@V<+t2reEIo|ttNlN?GC11Y<u79{)}(UbjSPz<L3eM1TKe&SE|@N"
        b"(wstVxA9p+81n3}!#b#uuLcFo_BP547VWgG1++5c-fk<vKvb?*`A1yl0qXSrPDhJQdU{e_u|hA}@EvTsO*m9>fAiUK;lfmnUQ(W!adjy"
        b"yp%r8uZf$zg&yPID&ZgSYzU#7!#mQ`gI1NBgw+zm-(kf=#=$K0Jav@``y-G49Dl#yo2z(~8SZ^F&D##MLWvq<q64QJ~T(--D)y2zW&Fk"
        b"#al^T$jfLeQ#;7s2b(OMK?kk`INFsF7eF=i7WcCLo+K6mWn(yaag<&<XYMGlmk^lTxt?l|Ir)Eq773fZ|wGk>`5{UPu%l2@6N4DV>hJ;"
        b";oJBMC4RhL~E=G@2MS7=Zx2obQB^(xMB|;R&xo#v1X}tZe3!E(nAC(1&G*y%>mpI`_C{yg{5r7fHU4?Jj+tLE$`q^GsO$D6U^8{o%XWT"
        b"77-y1kJGWr=AinRn}+p)B$7?S4rgH6l|4^Fe2}?vh2ZmtQys2k*x-pj_MlTaBasfUSme^{nEX)y5b#1k+TpvbW$}(@tFiAquUbg{%JwR"
        b"`Y}Dd-BpQ6qk1oA^S6wdW5AL4thD>!s$Q2GyKzB_sc6e{4@NJ{+@!3W$BkcS^&CPPZUs%v=)u{RnK=x+l~%TlpB|#Om9GFx1M`ewVg6K"
        b"qg|c0sDqt=WM2%Q=U*)92m{Eu{@mb<bqGq9C#N1m{Wsut^lCnA^4mMAlNU|hT>v2w4PjNOPDo-D6lSPiFpkmw}ZY-q^+Wjgw^!3ZJXHU"
        b"CyR;i2QCHMFBHcj+2j>Aa}W3X;w890Xytsf=ig1Tsoq{L(hFu#&rhg%jVbmj>nBEz#vRrr*p+V~N*l8*{27lq_2US>uu#+A&OUhvE{Z?"
        b"MKxIaAZ|yyCIp$t!Vz<59HJZb{RA_w@TvPYi8xX<4`^qUlx^^x`Qk9dJ%h7+lnGNuS0s(<@kI^t;!LW0W4LT^*bq*x@tRJx#l#rsi(4E"
        b"g);$R?VR|_71(gmI~Gp&RpK*Z`iU{lH><U{QhRyvF~J%%WgfjjC9sl6%ZBh{CN(x4g~{<1Rj^9=BvmY4OZZ=D=8yvtrJ+Yp;i_1RGh1$"
        b"b6v;62lrR3d$rXy!}8IEt_}Brey%RC%N!~>6IxD7iy^Y^P2||2XR-d=FuUVF!9X(^*P<(PdsflWRz}Z-w?R6djaa&Y8E3YS2Yr`q^tXi"
        b"|ah&Nkz6v0YbdYc;ZgnSllvkrJ>8j<AQB;~zXJ%b-w*w;3j#FJ(%8YvG1}AR4M+aoP?Gp<{oAI#<SOX~iP~UsxS$ngRur;}8D?AQkzlM"
        b"Wj8nKCTuc7Z?`x2RUC49abPB@ubLRep1vz~<(<oJ?y%A$vjrx6#jru{o$cpix*bg-*YL{80!qJ&#Z>SQ65r8s%9HIrATf{?pLZCRF#K%"
        b"ANnt(O&1y6xHivDjd|Ib8!2I2u4ZZ<y4cRcS)u_Um!qZdeT73D<&6X={x@BIEdZ@7_YVWT;^4DD>IM#0&3Sv@555J*iB$A7N}-Nu^%^0"
        b"EIlFUlCAoB!f`rUEq(Rh(@1Bq}}OU<c;}FyKcgEt+-2bhFz-TjtBP4!&|QN({9PUx*qy=nKJ>~4_<T(SvF6ccRjZaQoJe`p7#k!JGfkB"
        b"Prk$CA8%N195tUCKgxQ`a+E1^?a5b%sRcj1U!zyEj=tEgf%d^FBnB}(G*jKNSUfvivxF*{;?IGWu?w}Of=+O@oQCHCBaoE3<Qzp8HI=?"
        b"1o7Y2?k+@uLeN>vEJ4wihRuOd4JS)ujGJUim;uR;x)+16gO`(ZIt%Z`GVRuU4V^3m38lS#qhr7^iy_3((2^t6a@%Li)3t$f2G{D3U&Nj"
        b"2=8B$Ek3|mH!lo^NUt>tpgw25dCyN7A{Z590rGq=D)(oebiL~Gc}_GODQqtMG+cQ*Fw$eF8?!kv*SYmrZdT-r!T%;GmVg1bFh%61ZbV#"
        b"Ve^P;VCF5ZO`ng2la#=*VPPz`oT@)g11R12VczE@jvi>sATVv7ww<JGRhf#jH)|$@0<awCZ-wjGkg|iB1QWTyF;tZ-RLB=YG><Ys=a89"
        b"S5^0Y`#8lf9d-aXe*!Be48*fRg|5-+o}9<=!(1Waeu|r+n)Oi{Hs5&kx-=_|Lwiu;-`FA&hD?nmmiSS0xxfmK0Cvhqf421$)Jp7GR|Yf"
        b"ax=Tl>mdvoTH7rOpNO+rx#1orB58W7Us<)q6)sN~9jv4Gi(MU9QUGDw)~OClrZSg!S$k`zD<{q%YNtBeK5|4ZRcp^CL5uwO3t+cq^|%v"
        b")OK_ZnDVl{u0WgfbM`_ilnh`<?v$nI8h`_OmGo_3=NEeBnB^k|--J>&8c2PISNS2FZ<HyYDFi^uALjt!);q_1~g|EY6#(iM8J1w#Cxsn"
        b"%d?bUB=QvIRN3SLa)L?@Mrw(#o_O|DdxZ7AeXJ3r93e^8~PFKj=3^~2-*s7Zh_f)kLb9oSJmK+-G>kMY#n6(rHI*gm8h*KzGmA!?P-w$"
        b"zDH+FbhTAZKktwA(u0wT!R^6z=swL(L9*Z&F;^a*VI)rdj;88=eyR_CCajK4O7SppvOdQ1jfmuQ<otvsJfAPd@O<4o_jZrtBo<z*)+L^"
        b"#0%DvGX0(3>1M`Gg2a9)pio;h*Bx8Se$9BW8c36*=Uw2!w~0z)^p@V-Q;YuXe`zp?@iak6x;@o<;@1AC&5?vdVD=BX43@+E3Ijbi9EmV"
        b"`F<}oe5)Yz+1lR3i-VzPn=r>2NK%!x&uvHWn^LupP7Xt=7XH_MF>SC_I9rjcYr|C1MP)$VoL-yk&Z%nu{}_Ag?#8w(+cWdt;4p-lnMo$"
        b"eEE!}L7-f`X7Fsfh=}5B0WLwOZ*_N3xI4<Q)&Z>H^s$ReDkJ9$dQQg)5^(Q!cjI+<$bDp`^Z!P2xu$GdDF2_@caY6gm;&SpJJKL>|AZ>"
        b"1gp!TN@<CTDTndc~Sh_jOwct}1j+(?B*A>W32jkZSc?u#CIT+rq433oj6Wtyhw;3E2}mNL7(8oc+$1a#oA^__Tn18rmm-X#*wmW=|_jo"
        b"q4ZwO~#>rfn*y=&?}EDv)Ge#~-&=Hm4W%declEsa{FRVAv+AR(VA&F`2QLEw{nAVBcga$iBGZ=<3PsEN<(&c*jzRE46QJW6{4dytl)Wl"
        b"S0wK`6b!=HB$*uoY!q{p2D}MKB@BD=F0Z|oU**cswTwH(=5}Z{NeEG#`r8EG7OW91xFMR0&3u-xX{eV6x3T>Z(!*Zi2MTD5E480CL`*f"
        b"jpUOhl%B%b@8;jVhSkSB3yx0bzDoN&b%ghQamPf_OgBUFJ5FsKUo2Gv(<)}?D1Cf^4bZwqx`p&n_>5?*XIj%Jr~qcQ<4wJlR<&4HJ_oW"
        b"jPgG&}1(rgeUZS$kSGQ!WO%|p1<*%A|4Vez<IwP${S=_o88#9&F@7-}OZ7dv_;{3d5W(hRAO>vz1E`$(2u<hDhKJ@G_QqMw-ohNv1Fe^"
        b"%ao>ThfbppU?A0$&Azdf!3isUJ&!!UC(AEm0TnZ{a5<VC)8wW&^kwwBUxYZ+<&$K$5n1{QV{u4mHm#_0XnR6Ar(+pv*!_O4UpJ%|I1%*"
        b"cYzL!wq3n`PNVT?+j0G=BHyHPCet>R~Sy%m$6V8n}J46`6D7Ojs@_T<U>Gk2cydS1X<G9IIO>USV`C){ifj7>m+ZWev=3Q>k|%!?%<sf"
        b"y>R{nEgV34{I$G=9!tq#~wtBQHE5ArBSh-1-*E8N$+Lv#T|lh?x|oP<O&&8X3gG6X;Q`?>1)m(UUM+C_o3Ij*aAY(E5sYu2hnCu<gqOQ"
        b"=xG}3ZXB(k!$-QxX}P=xeA#qo4mS}(mDS_2IUNa$d0<KwpB-L@HN-C@q2*!vOjap5E?-(Z91sy|)h(ft-&!(anF>h>DMSkk94dJ6Cemh"
        b"hFC$}~r=*MDxfmKjbMb4UNjd(qG6*{O>^qRt6J__!to$C)n+l+i!-yeb?I59@1Y@$M1{kH#wi1byJUP$q7uOWGW@|NB3v&}dUr{wjof+"
        b"SfVA9PRMdNXaiz*DIFr#XP8`c~fDm2f8JCu6+7&>GbD@zCUCQ)N5ZExQ-@!sSFI4xjzgvU_#x&t>YPk#RFMJ_)OAL+7sX-mNPL>GfOIo"
        b"8cuSe&04?UAvi%S&^F&XHdE3dbPna5-m*aH9h6)?*wEXs&p3qp^O5Wb!Dt>^dB3y^q&a2kiUlWN$^ed0S;$JJ9YSYq8Dze$mNsStV$-a"
        b"EE509Qx9%=|u(VUCn965lqlBj1Z<mss=L8&H)-A78#cG5~17UTGr90rGniVs@J)<gIm#JXDJJO{MoR7d-dFLib5MTbL5esyG7pq#mQF3"
        b"{jCpauQRFZ=SN9{otMWC2cK>>5nvhj^T#z?LoLLtVi2$1UmukX9FBeYu+iT2P0m^W`U4DZwUjIKN(szv#W;YaO(Su1lvq?dBSGVVx+T2"
        b"<ES(iDchrw~ATGCVVP&o%*V|bp7~Lz)+u3y*7gwn{T6p=qzbi3+?3_>8PBQt<P952@;e`E)#sY@sqB}f!{GJ^D=yHd6CtDGB^03OwTad"
        b"jeD~0*cqmB#+T|XpEe70N-#vuU8AfG%y<&ji^{^>TZlBhPf3j1h73XaL5A+!v8MK#qJxsgrxSXZ&l+Nt)cZD6HW<}OCCd|S2|+)h)aZt"
        b"|dLS?pRwZuVraF?X}<`%wJhY(=BKaN^{#5F{jKN)}N5cvv@MZ~gel5jQedayo7(2f>pv!u~s@O-8IRHMhwJI180#Qn@jAtzFSnHORG;<"
        b">ZmqeJhEF)rf4RHGhb=v6?_hI)EH4*Vy6<!jY=Y>;2?me%5iAxA7{1dINqu3AREfQ&8%YrMQ60-j9)3!7am|`4%4d!883yT9~?h3Uic3"
        b"-JvJ`8%K!$sI8~*f)bwkNm`exXu=Uq1~*M<tp{6TIz^du?P#GbHro88t9@&L?wz75ZpJ>gx*ihzL=!T><A*r<J+Z^zo$|Upbaq2d-W{*"
        b"m&w2C88&sZ9&=?tJbQ;(vo08L>x6hIf=492+&yInS(b+l4Scmwr?u;AsT?+tXX~OBK*UfY<E;C&XB07F!(!RN(?UA`5a5Rp!MJp4o?@t"
        b"}rj2@J{v3Fa8%`2~C=N?Y`*YZyV1n-&2x`S*|993YFYLnH&i3KSf@Och(?<Cd7CthAz5S0<lut-o}X_P8_C>z+A!LLY+v*#ny^-Zy<W7"
        b")j5a4~u|_qlVecH6Rax%g$Q>l6BP{!ev2*v^&pYmw~F-3H*}c>Nzw81(;93@yA~-Th|!iwKoQ>uHex&zfI9On~$y|8|VK`GNU=rtYQx7"
        b"3sDAdx3Bo{)bX*Z?vL1<^THE_lS&1-T(ga_HRf2|M-8dn+#C+!@r?P+sV8#Y)(^Nl`651gy1Tl(#U*VQZ*)=IBi056j|VSnlZTm9u|SG"
        b"=?x&r+3w6Z)JkcnknTx|YyiD=1&%;_UQES`WEmmLtQ~a8_L~`JRO)V!y1wxF%PrVw%)4$N{q=W~r^T8j;OT$aWG`FUq`+`g%~SRYo4SS"
        b"D*XXDuSj%^Ew>7QKEnZdsE-^2s%yJ=johNGBs?YZL1NqsTmkd%ulI$bI?Dp5_+6z9s50Ae(6$~cNf6CejBS(xc?t4Jc>!0;02(T&ir_T"
        b"XDK6DF*BI8benR}ZVNIAHHuNOXjc+?@XU|Pi+7OD{>n$nEqVl^U*iH=fui5#5PS_`ZiJ?I%ZVY|+z!?S$@V#tmgyt36%KPx+!vX`y3_v"
        b"?2@Sh<p%JlE#o@_v3p=UiL);`)hWa<9*DQ~*n2N=LJk6Hhmse)v*rMaq2FF=%1|iaAS-0GQ(p`Iu~;wK!)sDMr~{3&vTCZ%sKd(#ctou"
        b"C7m7yJz+f8dM$lo@H;n#Lu1DIJD6(;FpaMHM-YRhg;ff5}zNHfj0@ft6cj%?cve-W8Ay7C{32(thp4McMRNJZ&eWA^D`42)1MMP$M593"
        b"PGKc|NUgr*7O*Q7tX+pqC1>yLIIpZ~j?903x$XKwuxPk9i~AQ}iOkPi?mteM`?ZW)-nTx|r^)k!KP~*aIpF!1787Q^Rrf>N#ND4i^8Y|"
        b"SJ8T~O*MCTRH@xi?|IuWe`|&T8<M;Z;Up|!o+uzH2POFY6f}#KXcZ6hp6%NV$-_?KpY2|+aL=vx$%qQsjxdQzF#iQj+san+rw?>HZ4pN"
        b"nE2QIeLG1<Gnv|1xN9P+pCDeTj?Ea+}^%T14OV)^JAXhswjUk%^cVDcRr^V?;~+VR)!s+Gc~@%t}nNO3LJ`gyxD{Rfb&^rC>yNIhBql%"
        b"MhNr^YU0-XAN*egt?FK2<HyaBbLWmDVoAZCGh&hYr6fQg)!$59yYAXWf>5r1J=<Z8%V@UCxwjyI|(yQbTdqDEvyie*u>Jia7T>vnTEha"
        b"{Be~Qg@?iEEDn|IrrbOPj}O@WH+lM&&R^K*rE5!F;HZau_vzV)3`MIjCH&Bfe1{DGuf<3&KN_XQg(CI@_DO$%GNX5sBy?FysoY7&ADDe"
        b"(?}=WsVz6}Y%KCm&rZrPv(3bYiVhckcU@;XKd#SR$QR_@KiswSRnCwgdj)RvMb28?krAg)e19tiCkeA#ldHad`_fMbWs&^}mmXj3Au8p"
        b"=is1&pJ|1{96i`b?i}7^^5m++QQNJ{zhX~!$<p$ksZfBXxGg_LrD{!tX<iN|lb6tr$+Wft-q;2EbYIedRwSw<xEbz~FpN1!&YsTY!rjv"
        b";Mt;#SNh;ldFlyZ^9vom^bBLnV3C)8^P=F7OiLU~o{@!K2nr_JUepliI7QCB<GG2i{fYaFeg>wy-cBxxn-BMq}+P)+JYFES&#GzLGZoq"
        b"+=dDb<=NL?$LScnbUuCo<EM^BdKXRZL5eDXu*$q>u0l@;Zry6-KD?R%wCWCS#@VWxO=BE!*>k*v~HeK0NVRfKre<yt23OqIr7PUjc|(2"
        b"d61O1+9fTK-RYn(aW2MbK5J$hJKRJjlfow<;>(YB`ygho<5?h8kvtf$ksuU5@s9s`ODsLsrC?4Q-C7)lkr*cU}wbLT-fa%55B5dISRM|"
        b"L3bA%DZS|XsmPJI%<It7oxu4YxN6^zZ;u;{_QI=&RM<D5v#SB$JpwPIHjYl0_vCRY5L!iU(-<e8*PA3uT&$!QG>`K!$?_a_M7RM|HKP}"
        b"_Or$6h7WyKWvI~W?)v3w=OQ1DOH`yAs9N#YuvK6I?R2?<Zb1PYIUzlAl-EC9B_E46#9yjnR&LaVnpQGP=m-)TVxoQew)&UcfEav!>Y>~"
        b"|vBghw)SLQk0J)^`WW0$m7;d0M$;UlERPJ;>K^hlJOTMbRKJcn1`VJ^q_kvF#Mo5iaAgR&WZg?)8>M`uCT_4^N7aFl#N4JoKRIi(BoKx"
        b"?+WRBc*qE9w|LfTdRXM7t^0qulhubIn;a4d{Hzza?`G<K6R8_`*_|c$u--IMK6G?lyQJc`~N438<Lt&GqKHc6Q}6COvC4sj@k-U<$J*q"
        b"9<?Xn4Kev6W=Mj%CCEhzf%ZjeY6C;(6Sb}b*$X)aAX%=-&AwXQ(LtGfl*<%{lsb9di;SET^}U4P#qNkS`wc}?DLQX8UweVpj&ba)rWfD"
        b"fS1CVT5Vlka~&LsR417G!DA}BZF0SL<#gZqa90C-P`)4fsePK&QVpHx**G(P^xryuZvKP#$6pjreFd<;(U|Amo1d!2OPcm>OurV|fB5^"
        b"qNYeg+tgMy)6@)EFFTMDjPv2qy<6WH-PaK-DNmzYRF}i1Ts;~swkd}_>ogV>}rV{2dYT(f^NDMxufH9j1j*6`&HU__AB1C=3ky-h1GdM"
        b"_4NR^P(#CrXzJ)%EJ9uEX&=Y`VC1TV2~D%s64^7qfgZQ+Rl3HmU_Ku+$9w>mzpT)9{={N3{wjszg{g@OT!NVha-;4K6CAs^MVs^xmyR@"
        b"TJB$473`!L+9RaGhg3fl7!E_t<@e>y~z>?t|5AoSORIvk6lFPsrjQi*9fjXYIEi=&G~LlGYFAp9`lJSg5q#y6e5a{1yK--BDWI0{Zj$%"
        b"%47P6)1m6&9GGctsdQTHTksjaou=$8KrTA`ndBsWXN=GMbjudpWB<Xn7B|$D;R6$VUlGztcY+usEV%Rw~VLA6Qq5ShU`MYOm(Uvz#M1^"
        b"(@wNTEyedsf~-YpLgnMmpIv_3`6lN}SKDN;EtILLf86+PF_?sY{wDLg?^hjOMu@Ra4Ul<!6;~~=C^=RQ#Vl0#s3hAOdx)qttxgY$<imU"
        b"Gc0U2ZLJsJ>G~+Jz1du^D_S;dXj;Vea)3c+mZKEHr;Lry}#b=kB;>D{P=VV=9$#(0JyO3eHSe_|8Jg>%YU3Y+P79?ruuG{(vOiMw=(mc"
        b"2-bvD2Ax8Dl`ZNGu*NM$+gO?kw`s=jPU0)o((#L5q6R%4#{??Y3`5pV{wAYeGIw<c2@TKYC}ay})n0R;kHkg>5L>WrQ@P*q7((DS*}iI"
        b")^neIfc?%y&4G@-^F>ZhY1aD_;41a5VLmB&}{%$oYP}L!t5Di!5$nT;JI>HaF2-J74GOFi3hB^^;4*up;-K6y4CvELrwU6{e>x_@T~Ac"
        b"qt2$vFlwy?WYnzi!sroS2f_w#?_A(#shY2-^g_eGD`NYAegxGDGO3P8|OQ0GTnUOg#3h$>`(rD9we3{Ugy6eW&a#MQ+9N_y%wsgYW@N!"
        b"`dS~wUca?XDQ8dB5ZY}j&VU8F$&eMP?L-833s$``Xf8e}bfhn8wn?=-<Y~$J@leK{Db2Z~J*y+fl=2tmQTL$CquaIN=-4m2M%Q_&?g3m"
        b"smqii0yZL&Emd1VdVS_LBLMDEWdhcG*f6IoX%*HodQ$HQN23onw!65~iSJ9?wu@6&h1MO6GCDu{S&)sR>MpR8Zahg2qZccxhAn~H<yc)"
        b"Tc@1pJDwMp3teV0N=xaDJGO~HpVRI=YqzZ%)pks{)=!aiX{U~>S71N}MWJ^H89eR$+G(ersmJ{q?X8mP~F`wP3b)RbBXyoh?Vm@{<Tto"
        b"XNZ6uGjrj0aHEMdSRc*WeKikDyHynXi`N-uDmb_d0~5b>=mM{DAD*9b{f!=+43Io%MpT^-{|rL~#Y%aSo8q-m}^swD&m;xm_F3qwF#(|"
        b"9V{cA#eM%#L?e+M`VB1)O<-ghHrjOEWhbawgF?~3}&ZHJ~7|L8eLSdP3GTPIF%OT0%y%PJJrzx$6Hk^==D`;Irm_HhEUeqXsg)3p}gwl"
        b"L%)P~nRk(2pGzk;VJbK6N1i>TW(iwxbzUdtCnZ919`3=k<f>-U*0CeI547vPJ~L<$weN>h?h=5kQbBkGFf>d-V5vwx3^gsN#i>hpP?fN"
        b"_j)vBh;;k8$bfu`iNDHQSjMy^GX=}dN7##p<nCax&vlNA+>v5~mWRt!u_0ieEv)}ncII~?F@q=>E?$~~Cs5gq#?kqRtY&IrHj3=*8-=w"
        b"g+59Y#Z24rV%$6o~<7wkk50iwE(OX}xoTAW(`0J+uWuh6*#gKf=wl*;|`n_Q2+U3f5bT}8dk%h@e+cnyb$Z;92SuXn@w*;mu59}<%6t4"
        b"BLakozW1O#w0-`17CQe<XZK#wsycmtlW7_C?ShY>mr5u|d$3Z7?cyO8nP=e~XO!Bko^&Kfgaw{0vMBG*rHthqY6*DjRorlZ<j$l|#A>4"
        b"idd}L~=qcFyXpl5OK(^)z^rQx37qWYi3s+=s;f7K2Uwh0t~d1g6m@3j_-l6Z%R$OkhQt1`cv}nnPU3Q>HBp2l7BV%+_+oPQ9t!5>Ta<z"
        b"x;4+!7n#KPD7l^aa0c|NIBddzU9IF2+ei)#Z_u{g4pnHK<Q@JNV(1KJb?J6%iYaozIr4O~cDU%F#KLm#=`X0l_ZhOf6DI0Dy>z1x`_1p"
        b"U%rqN5q)m&aeqhw!fsbQj&|ep`*7vWxxQ~D6TZ;S9G#Q-=&~CrX{|Y&3$bJ`c{ma28plQ5kqN2HXuB8$)*_b<DF0N|L>tjqMN^+|6fi`"
        b"^-v#eiANYI5FvI}aG+ZR~Qh=C;sQ5yz{4*<DRppjV!`{FV?aBFkWO?twTg5#oIz_x=nkSm!o59g)r=y2%GPFhGb`FRn1Hh8Qww!8K_&G"
        b"D-PRK~i|`#mt$*-<+RL(h)X70p0Vg~fP!T73;DU5HFA>7wDH1q}t=)hRI<h$v<0G#?wR%1`c5R7JwaW8Y=A2k}f)BUnCcPI{FWVd<@$S"
        b"P2Y?Ykb|7^^&_Pqxigu;d9H7+_iuq(f3wNh5AM4<Qq@?v!>SU@Aeis{-s@V89?$7wK{$u?~p8TdkOk}4cD-GBs_544{+3!Dc{m@>;8lD"
        b"PJ|g`|D>X}O`fd1U-tLj{_OY>s8J5F{?<Ny+EV>t9s0|oK)Tuc!T$GV@n0YHhJrZ^`*`;6v_EWIf2;aO_v5=C|4UP$?LQ=G|Fcq#`~<3"
        b"Hod23$fZcrJ;xO60asmgVl35td6IQNL-PbZsG&>gUn@wA``AS8Prh?bn?;P7PRc(_tcDonOPUrH<bG5FvM*cwcUfIR@XxF-te3^gpK1T"
        b"|NJY>6P6LtP1aC^<i4}z<~g3h&(<CTW2gin<F<R2xa@jrN=`}!FKDD&~VceM_vRs9tQ?zTaVv&GYXSji>r4{6Kqa~(Xg|EQ|ji+ISp%h"
        b"3)0oLFY(Q*Mu|-{&h=k$b-+HT{%;)o1@hKn+)LY>*#66r9}D{2|$gBK}LnZeL^k-^17jT$X%V_`d@F_Jj4;l#gH#;a?-KPobFqBQSIg9"
        b"rvHCw>xlPkTNhNppu2te9bVgT`khmNH(krVdd%on4L~sw;*xK{@OJ?)FI|<%#@b+_RW1LLLI(X;WYR+!ICz1(ZOs+`fBE0J;sDSgSe(z"
        b"w+cs=<fmze(yW?uR_t8NuD1bHcCwvnbjNk{wj5nAXGc$t$}XxGuHpfjXqv7S0@N9ePGG}{DYIC$)vibL*Ccopd3es^Q2EvkBRu3@hjfT"
        b"kXI|~xa4P3_{i90=?s08BWMQz&OEm3l?&pGCildVT#@KRu4vceNx|m(&+3r3V*fJgxPT_8O;#t<kICG^uuMNshxGa(N#5ZQ<Cp}us&aT"
        b"?J$?lG^dRR|!5qfHr(NIzd?M+WZF$wb{rJxLW>RgS46%&m?N{N}^N69%G8`W6Neiy7==tGEgS;=uENM!yDE+nX_3g9fhdTr^q>f5v9H4"
        b"#Z=p@DfeGF|kh8T+zQ=HsdjYtIJ0Z(C2W=a|FF!xP^E<C4y$F2k5~ZeqFHTUYDpm}ji?EKIJ}7Z<?}512k<Lod2y@o38Zs5<VTx2*j&c"
        b"<HeTlOZGAqn@sw|1kQk<_64eJXz0t=rj9ciSi#uQlgNLy5rA~tkbXWn>PM5%Za<L{;A(04#DsJC6c5_)(1T)j}K=vKLeP_son`Dt7V+g"
        b"v)C+~XD^IZH+3(sRLP}tOQW2^#!6S0+X#{<46_7h(MSb6m0LjE?DTAz()8jK$Bc3VU!LEPPKw%2_U`jK`gGCu1Himak5u_%@^EEI^<<k"
        b"iqkktTV(ml}yn2Y{x9-s_r-AQ|vAK!rSO_rQG*L0z+dPSBnXAkNo>+(TQ{ucty(p);Ex(^3(IpWKWeMRm1?|r4<N=3N%Up^ex<Jq{h&="
        b"@n9}u~<xiGlQ%5rN0NrkD~u#KqDx5y_vuWcphu*b7Fbj04tOe=b+j;<X$ARh;#*5ANGyvFCH-LH0KLMtF?>J?8cH&<Y!OOq{?eG98AQ}"
        b"emrs@8IbG0)deSUgDFH{?`%@|kUGrlf&GqU`!{F<1VA8dh?9_WF^TG<XvscYg{4T?WLbKt4hdk$ddp+l?&pP~c~a>uqSN{-+Oxil~bhK"
        b"Z4^LVLf*zL0{%J$9IvLz|SwO6kvu%mx?8`(~m-D0hps2pDuyn7Dd>33f|{74g2-`dom#!$rvG{)(%{|L*|PP-Q_t#E~q=)8C_>yInO$4"
        b"2T7KP_V?QRdIb#3Kf2zAoNjbE#y;G!2HF~k*3vJU&pBVA*=0&zZpqE@$=1i)O?!9Nw><c#ap1SEak79*=+|k4`T-6_?Qu@ITD1nZ$cs@"
        b"8I@nZy+ri%Ce(%z14PZZ14qflIv!-vape@xmJrlm=BU|&1SaJ6R3i)ygW758T{#w$#R(0GozEXI<ZB0X7NNVLjRASSA1$`<lV9@`RpL)"
        b"{O_=ojBX5>8>$AD=nfELjVVm)1`Tf#})t{J?*x$MzOcRP1xN4C9=F8)f#-olyY6y7j;GPl*e>bD!ud5x62#j;y<`Ef<h*v<Z??_$2mM8"
        b"3CSxs|z}WFPZX2bb45N4;wg%^&i|HyDsA^Jh{vYS_vtkbg_8|C*$1!Bi(tFhR6FLO+u@HNcXP7=x2+shF&3n;%->XeZj$0L3_mfiCKX5"
        b"hku`WxQ7evr}7V^=26sS>jmcDQkOdV=clO_jIYnFjMW6FQKe;**Fhh(VgQ0H;)Ruw5nWsJ-!PKNgl~dDQn2@0J_G;JLg8{M`k4*(gwzi"
        b"7_T>=>lXmJu8fJZJC^EDkVVmiwwz|e=CLO8*PONM%V4BN*lm^NPWy&ar#4(EyX?{)*q(aDk|RK@!m0A)ouMc~^k%QQ#I5olW=DECP=2H"
        b"FC~3Q$5_6!47z`q21#cDaV-h`0K<`*f&uBBPdZcN(yNXA}H&zzWxm|^PIi-SwgQtNyWs1~gHo3e2yVxK|Pl@hWSyD!^NDKL8j^vnOLw#"
        b"hh6KywUNSQ%-dSa3a^3E4AWUGq}eC1k0tqLVNhAA`AnoD>Y4t^b=_J(W?*1njDTX%16e=kCszXLFhQ@wrgNk$K$zhQoYDJFIgG|kmN);"
        b"?CVn$#tl9fYXrq%C6_Hh6{HSteA@XcvZ-TWgJ@rJQmbr9&aeTcYbsi`KSbd&x)zjGODqmm8>PzQwGk#W~Vs&dT(5Jl0*z%PD}yds3%S8"
        b"42OBRiH2&BD*Lt1wfCCqGspD@Eyqc8Hsot*NKn<47y%7frWJ~hzzyuS|-hIn;h<5f-cr+gbpjKZF<dDGgUgY>{MH1^*w_1RW`VlTD`MN"
        b"7<A>Wm`hX}xpHp<AF|iG&7oA~w;Ud%6cbb3$!SK@re{E@NcV4*!5>${#q1ve^^k_LTzFnbIXJN~r!zmPB0K@x)P+kfh^WjC3+N^{<Kt5"
        b"zK_p6G)!Wdlo);s`78W~-ni>~W_>xoo=J}{3<h$PK%xGzFTI&M$RZ;BsHH*()|Gti<DII(Fy9_N4BSyFB7_#9QqQ15y-DFgw0P_%?KVB"
        b"?{^%)%hY}2M<2Soz9hJqUawCZ;LjFpVQ>r~=?n}s*)L$;Ad^!8S$S-B=z?c<_$=U~JZhhg0`>Q(GXcS=hzoEr2|?L5J`0nTdn7?=Fn+h"
        b"g+ToQ2~<c5ZK7M=|3Jvgz8Nawl#ruQZ(`RplMX7RQs%ixN&*Kx_Y0Uq#yhq2+0E;~=rBIS(<PlQ>jHV*EC_F}o>zSVU$%aan+;E~2b}M"
        b"l4H1NfAF$S=8F!s4ST;FmN0@RT5Qbp;~o8uu}8W*hW>X?fGPMZ(7E8(%_;7JZDw^s&?AvwVO(muit&&Iq@uJ?e}v4VsN0H&_C72n1uGt"
        b"w-UuQ%!xS+P*UBZmdqB9i+WY8s^%h1_R5TKOsdT4S*~Ok3XDx8dS<*rYfBhiT1brRwt|K#$QgV&hh{L@!y02lbtA5D%VJ1Z(y)_~UVw}"
        b"#f9v4F%<eY<@OOGo1XlJsnTmRzQ(MXdS_djx+RAe)+naOp$`Y#(O@j&9N%=$Jkm`P9V_$soa9CDEK>)ahfC-I@OhIAcZv!(y#Hkn1(va"
        b"S$H$kzfIP~Q6mkp$h!tZ8hU?s2LMF&6YiJ5qnM#gvio?D+zmwsO~$B`7*{%(QCUL5Zh(<t*Jb)7O6z}Lw|0J~>$O3};W5GIszF44@yj5"
        b"n!x7L$zRWArtvt^Bby<7(9+x!XVA(r?qOS5|ikyes>AqYIR?qC)#z>qZSoJJ5OH*%cNqpPx346iBHVH|d*>%tL6KZnop1WM|L~7o9An-"
        b"DX|mB^A@LTSqa@%ZF4wEUt8B8yN4I>z?SHZ)%ia7|oN?it?qFK4#?td}=wjET^?<vEReWTgfIEyom|bZIFDo%s9Z_OInR5W`+A}3c_|>"
        b"?WSb8ZxGCh2tD7ABkh2o0huWm`ZI)i?QNvuz&XSXEEQkghrBs0OpPVOW}~)WtUu^1hse92j4tK>58NfR=D%>4uqWJQ(FDI(a!`UCqSXE"
        b"u@3Qp&<z3bd{}=8OY(FXdZ@9~rdh`VV*~7+F|9^0o?N9`)7+F(NJ6M#C8cHk8sEa`ph6|%JiQw4O`ghn4(%f&u=|S@$4Jog2<j(kP1`s"
        b"3)eN`4&@J0+z7E+$!6PRJ@oG#7Fw}IbFwB>Ep5zq4*2Xv|=7WMZ6vvkDL{lfZPtG+7WcX{FcwnT5`Y72WIciJ#&_x*RE@joL=KK5x0L{"
        b"%cM4?)U?B;@0g8kOAY@M(+!N&GLOF$a#Xkq7jm2rF@!f>3(tV_|yB4wN;FK$l%Fggvn#8R)4uGf~cx)F4&i^Tn6-tR>j!mT3E3%%<bJ*"
        b"XhP?bw~8G;^4GdfYm)QDQEVur^XdBj)}nN9aD16#>GbB>O7`NW$7B_t@ykPq`kTFPHS_Ydd;)UAMsc0Hb}{*@YxRAdW&YipuWG-y|W}Z"
        b"!=Fe%Wt8g;JNjUzPJ7;3<=RfqNE?6@8jgiGxYR3g<|g$p-*Hikx~J>5z|NyvV1m&z$?TOku`r6}DNBV+*~0E?v{n+#<%=7+s#cqcQ`Nt"
        b"|`4pKRFRa-U)os;V+=2Y;BjX7vA?Xk@@2I)m)=1k6eBtq@yusv~td+Z`ymaT<IR^zDoM{m$;LoAml7RbF{!nDxr!Q|amjfyA-Se?RS1R"
        b"lQ80j4CqBV?l)8WFhna1%RQMo{q2bpaG)D;uGx!QcIILT5u*UZ-?7EEGPw&Wa1l^(R}n{SB-H``OD`V!V6m4-rTwIel~vD50^4G3J13h"
        b"O7Bczf|dOU|M+#R9%&qa&KxwtaY%<@daN8~kFL7&=gI<Q~6@0|P)OeZ(N{ni*}7EQw~j$J}sz*|O9#H{R2@>ndOIE<o~hdrk8by%jsTX"
        b"Zg-mqkplv@|=-0iP07$o^Idy_LEIQ$Av7Xss+TnpNa_YOA(xCZV%QHwl2+|Xps+cdto&`JGJ#Qi@*=O3FtU}T;0dRt7-N6`^|3ver9eK"
        b"H8PK;FG?2}vW`*nib-Om)yXYPT<6-x*z$V4PmG<mDj=JzqppUN)urR{!{IUjY}-;&PjA`qJY;USxBUL#&M+}_Bg)^lBhFMg50pku;+G1"
        b"~eoxZ%w}P+w+R5y}_Rl*G;dyd``aP_&$<GZ3k=<86Jnj77Zm2zNdvf~|#XFJo^a~l0kd#ksWQSL?hB5z~AsRuz7QmSSHF3R}lF(Ah(+J"
        b"VPDFzDE@IoA`34vx%-}I=XN`mmuQ|DiDCINI|{de!oF|SpYbkj8KnY6o@8ys!?{i~5Q?e}vXqB`qB(S#CUPRdwQ3_08Q=pYm(&cKS7*u"
        b"F4tRt~Om5uUc)WfIKdgQ|w4$UR=oj=T0`iM(bl_Nz;ZP{XHnk~#kNv8(i|aDCrKF=U*jYtZ%B%-QRsE%1aueA(wb*hsrO&$3hXH?i7=m"
        b"=4Gc?mlk(Fk5)B31Ds=t?|GlV~UAcU@a2*T8%Qcsb5NLYgwuE$<3UKf%fJ#(rVRm`9YpV(UiN+MR*6R_YcWs`8iA04ds<TF$r07#2d;k"
        b"@LXO~5|SaCwqupy0vi4S1&WBj;qOf}4yR<zzYqK9rfx-^*d^fGUiCvE>^$I8>bKB9Jz5Y4(6GbpBKkD04KV}=XS7s2a!_2Y)65ENBNSA"
        b"PUZS=SSm*dft!txXG_=J~SnQBmRO`O^e%@YY#u%)F)LfGObSuxinx*tt?K1kf@yBtsrQ->%rp@I}V)nkb(zLjvNIYR4fjF3m@GUnu=e+"
        b"J<Wg@b%!b1Q$M09*@=gbJ8LwD7QM`!g#Fn4{oR$?d~n}eb}g=sE-L&;K)6y!}GpWok0bw<~e!mpNBGg5jN4t8S-CK#7d*TD`jGPAnTw-"
        b"R|6i}`esym<3&XOfvu`xx{&3x|Nbid#EsvKxhgw-F&#ANqclC7pkHtzqR&y#&a7idw*<4ylA1>oj-RqE*^N$Tb?4<3pJdcHO!HAl1VBP"
        b"#hh-y2o}9H%xW<{lQ|fyyUdB1HU^{@7*jqAvh0M0|q1bEM3x`A?v(q*f}1_+&Xl5(q;=UAyel|{VUAtwyYRwY|SFP>$dD@d-MVn=blT="
        b"271OCd&isLGvyP_vzQ7|!Q7**r2~B+p=Q1+T|CuVnBT8eXQWvqjOrqSt}RB8IbgO%$Eu{oOnr?vE0x%8dl%;!Tr~xUEEr0nvRQVhGJcE"
        b"XLxiThepK^A{H0fpMPtyLoYI7~ZZ<43OtCZSCnMiJqa|<byMXpK#PARjORXkTrg4KP9=C>5M56KWGN>FqP+Yjk7SJ<Wi5ZF!1FU2zy(6"
        b"o?WkJt+l>70^aS4P`YiVt^t+QDtwIr%Ueaw~Fs)%s=7&s@=Jyn<F(VDx|O%fwe>52+-VCER0z<^vYWIQ>@S3eoO)?LvU4Dec&gF_U4g^"
        b"JqJHf$ZhPPbR8%LTUF=4}M7iq@Z}vFDUogo!&%TgYmB{srBUq|M&#OMr;N$(QFfo2Y`uk>pQK(#&2&e3tGi><j}2prC+{=+7ym8}LXj("
        b"SPlVoBcy*;D^jF`nQF!)70M5j;LQa;upV;tp_Q9fu~!^2oj8iB-gTsp(TsV;yM(EvQR3+))Zwdr!UoW!Dy;nnu%LUGsMI~Tn$d1qA;st"
        b"+87;&cRNzwl_|4B;CjAkV>7;!2J!@ljzmee)(Q5Ua+NtH;dP_H`^LW?rt6|_Gy0#P>Z1pHYmwr%Dckep>Sut6I;|H16q?Q;aEZx7bgk3"
        b"9#NQc|43lOY8iZ$icNsgtJC(K*k@l@UuX^_63<q85Z{wnF7iwUe1lzH{_Iy=Ud{cCXpDXNZMH@k!>W_6LiyKE5*8PI(se4~~TB$Pi!>5"
        b"jsmU&YZrk<UW|Mf6qU3LY&v>X7fl*g(|ZX0NMB2jU3Nu2iIKvaoUL^dS55s|QnNy-mrRTGA@7QpfF$J*N)fi2JnFr}GsQ#GZAP+h}YDl"
        b"RgmClCd)+hQ{$FBl;uTF2xY=ybg`D(E>rwVU@69kbzlSC}r=yxyEI{%+kugFTy&)dffM*8oNPAe+dtDu)mp5>$><*@nqn*ruh}u13|?Y"
        b"*BdFl8qBtkvZM5U8g~pQcwA~<BYWRyB%jeIOa^-VJgg=7Tn{HZlhzrtflUryC4l&54v}qi*ZKUS0QNR=JR22NYusN&+p5!eQtP4JoB5r"
        b"YvFb1F9V;hR|s@qWOhzEx-j1{CRy%WWUMTWcX`AzqnqiiH_UWT>^1-<x_ouV#oEK`dm!-1Q!~wnE>np7xa|`s`>e57msgIOTD!6A=T2j"
        b"l=XJ+h`PV`R=eDT=vwo0_)LJhJ2q{Um@2RT0;Y9G!RZi-r;DP(WUfCQ8>O(|5UC|mMQw3_CaC(@eX&(@&v|O4MYa=51b%4@tp|`GaYSx"
        b"iBLR%kH?`RR5Hx#}Ze>J;mA5{dyJ28f-=1tS8r1)S@URgMM%1S@0MW<zeGF@9GOCwFahm#dj@40a|D^*r7cM?+<%Z$D*?MS(5j4RI`b@"
        b"u?0X*z913e1S9#^nXyqvD{fn%1yh!{Oqv5I09&KR7ab_J{O0GQ0pef4p(+C*8WyD9hEL?lWRU&hI$6tJ~bWWPEacv3?vNwrlHu9#wSK@"
        b"=os|4O<sqcRx6pKY@R-{n*w|DAT~oyT+8+e}d;clyc9$<!)!?0o?XMl8QG(MnL&U^)Lm-u@);eg2(r6qhd?eEk)_tI=c{Es@RyuWu&bg"
        b"m>s&9dhlkUs3Y@`hL=aj?)y^N7tSp`q`{PR^bY8Z16|TbSiwY@KPu#W+qGJDoPB3VfyZAN2gI+tLhlO*%(J%9pqaf_JGXC6fWcPs&_El"
        b"7Gfe7l=Tg~=L~LIR4<VagU^VLrxGFgxV?Z`ZX*y=LWeQ)ZSQ2O@y^U6snO?)Fa7~UBEh`H_HlfBOhP!*pozNNdd~w0*%7i_0G(+VPWvP"
        b"wnfTPUU&<&f-FX@=`CS<22j*Z8!g(pSCLGrqQz9#^nn%7Dm;A`5nDo2e|plhcL+Fj5c<!*JcUg$=^wy8r!dmLNI`Gvuw5V8H~waBxy(&"
        b"?>X!lgB%(7W`0{{suCy8=(iQ8Ce{51F)&n^;il>Orh!`5N-WkM&IPr>w~oG$#0+EH3K)<R={cTfxTRjW6UgAZQ&Lq*m~sjE4HjX^{JKd"
        b"F`sQCTtEVug_AIsN^EdPaHa8J_eUmy{ZT|ai)=3VDCRUbOc{-1ir>7_Xl{`PaL}a&;}uW?>7+LRN%@8)Gdq6IJkTfA}ZNsT|JTLqEdr2"
        b"7lqxArq~s;d<_G}x@R9<W|O#gzIj4Y(P(JFFr<}}<x9En)~ba*H?wRxCvQscNvzIpb1kmq_p^4r2}uybUVM#nC%mBDC|k`+9$<%^`6Gz"
        b"iU=Z|N7n*Wv@*&~^<ok}uK~5%c@%Aq8gjAS111sH%y4S9mkq5VLLKH79gJOre0MRs64+v=#gHG%c(1*!OZl_kVgXJS<Jj)K$E@@kXlb#"
        b"OoW^2*jy}>Q}%Gn7KU#DKU<#zbzRuKc|o8bCmoAK^ugrHi4d~Dyp=;Zhsj{5I6a_6tDCRkqCrw^mbDOp?2*Zj+ahczhs@blF=yss;XQT"
        b"{&B3^1B{Cz%z^n5o5<N>(31mTRhNEhpynKZ;LtV$NE1TfR?08nAGZ)>q0B!WU`^+7FYn53EY^;KnL9;wTIPT82K2X^*sBZC<PPvxX?gy"
        b"g=`S^yX<sdt*-&4E$m#Zhk8WX}>)A@KNojX5PLW9_LFuY0;nF6agqK8duv<hb)@L!|IDWX=#NcLTE_?J-rJg5~N0t8cOvU@R^zvAf{Wl"
        b"R1g(Bmgxa&V<WwdZt-k&^76Z$AkAvN>s8ix9ArPxAJP;dS(!UPBvtud_YON>Qq}R<dx!kI(6a9*uHQ6Y1sGpQ+t+Tw=bu$#hIWq<Y1K8"
        b"*qIOs@B5R-|yB0Z^*`Jg+l`~m7fl3~#BZNoH&gIUhfQQk<gvj~;hA=Epl$tjag@urS4rWk8{EN3@MOt*eK>3m!iVJ3ysX8UE;LpE{Q@="
        b"6Dzh9!T@zRjxF3s<s{ca`pwdI`^=$*v$%uh^p_sucJ2|#}rym6K(5;rvv$5aEI&GkZwk~O1VCXJRs20L058mXXeX@yNM2V2P_a;?F*z;"
        b"CS`LRXYpY#ds?GmnBd>2<O=yLpjUQVDBIA4a(x-06bccsKR2NF`K-gW8eU;zVdpW@<!OQe-SZ9TH4ahJ`dWA4?W#=<O;C4}lvbX#uNQI"
        b"WV(|<l=QUC{gS)^?TbCsM#G3%&uQ+9g%p9yM(^dZFvd0cJ7evSZ@Iv_Oc$U_EwE_<p`5Abs)>F>zF^?fH?iE=B4B6#Jr?U*TUHT@>z0k"
        b"@nrqUVp%66B_E*SMbkLCkg5f+odOMIrbA~N7OVMiE1LZHoQByU$>V~2sIq#JW8JV<J_i{zD_5o55oF!&MozZVPXy;4FU_00S&D(3QO-i"
        b"`=FvW)G~vWWNQ}?S^BB*&mbV%5vBS82cH?3R?Cc;cqkZdisv_K-6q+A<0km3%l!M%gHr24Tg|{(4X|J@EtFipe+-B-&6{6psx0NH%;L6"
        b"Str<>N_SLbgd9VbcW*?qzUycR<H5Ke9^s7c<r_z6XNaK=YueH4X_=rD9}z|Y5^6b>93Nxa<s^kW?QFQJM|SK$3GZ-LR?nNmIb#b3=wsZ"
        b"oUuK<7-CxM8$g0ymTaV{=Q=#`2z7mwtSHArG?b7Ueco<o7<F`p$`Morj*ZlUP~METqYd$rz?LXJpGUxqGaQ2tNT;r6f$ZnB=Q?0c$U^Z"
        b"?ofc>L}Y@comRZtqHsiGy9?xRDUZj9(~5H=Lc;Z_TOCEveJqO(ZCEIhZN7!M^IP^FsG-DqKBn0gKl2r7@O{>U0TpOhwKbt=>}q)+F7?;"
        b"0(LF7+ccZ&%t66^PWD877X^~#UTNEsS=Vya2YwcGfS+`l*ibf^?AbPUlk-{+eR9iQjVk4geUiZIk0=h`@s?la!;ef;k)+k#o<~b3!cEg"
        b"3>)Z@pLKPcO!%I@#tYFzSLP5KSJS&gS_s${sJGC9VqvX9oWSw!febJ%W_RsT9VV!67;IZ=oAIa3VFSA3oE}-fY2KTn1>#j5}=RS9>tab"
        b"dL-%PBz%-)pSj`JT>C0WcHIH$b(a6K`p<?55=Bk*{@RJ64WKY<=|o3Z^>c{!9aL}C*a$IZ{~t4>OQAj7B0jXXT5AUQs(CL&C(z<_B1C_"
        b"Y@tA*L8Xk#QrTnWjMK+ul+$UGM_URyCwX5kg`MgVx?yWTP3dm+Q}cB|WSeVaJC0yXdswMe9oayVauCQ!%fer5^!8DrHb75=;+~^;*Emr"
        b"wtoi4un`k+D6iOSohM7eM>@AqfTbHI8W{F@}}+dSc)D{5pL>c_c&hs*~-Qd7}9UOZNFaVs8>#X@Ryy>t+wUfu}2Pb){S{reU^{!^A}+a"
        b"or=lwi~TS6*{#0$gQQQF1*|nwA~YG8uJ6Eij?fx}5IS5m+Eu2_70dvQ<zwBtJPp{MD6W`o%F*YK_t^N3B=v^G5MEi3FxTu%UZ3dQv_@n"
        b"vfuydg164{`z<kSAWc>abX7Vu5!drG{6{aq1S4X`)4^_Tk9JL1d<Ia4zsf#}9OV7@VnR}eJ7@b-4=5gzZ={SHUF<?7H`lV^KYgnoix*J"
        b"eV>hf&;_RxZM&LP<GAh+r$Wg{!ckimJoW^r?ue=>@w^&XMI**V7CE8E6EmYQ)ocDTp8mciOfS356B37PSUrgiIqD({}zA9ukWKfCGj%S"
        b")gScVR?d2D~jaJgGc39~kYd8|kQpp^NeLMbJVNJsnq)Mr#1oq#`q7u+yc{T?HxC@ThJCFE;ZXbu4%ooSe^%tm+ABZyb*cS;%@#NqQB*$"
        b"s1an34~NidtXkpH5o$n@!_+HOS*tJY;x}R*^(E7vS$^`{4y=(yGcjuoIT9RYL>rE5R+^Iptb)gyZC2xG4&K(<PZ|ehVrYE=7<T%?C_>}"
        b"$Z$b&O#~@EjDZqn1vHAVzYT8*3?(z;-l73@rs@S8^H@P}nxIlx$eWj}SjuzpWQSSVn_<yLe`iW-2rhbsx7L=t{{G#>GYLCJ(Wx_fslT7"
        b"?S@opXKi2$#K_R8TwYfzw+}BjbFDF;DVH+W8Om+^hGMA)k2g9?bdvWo330$-C(P_~TrqaxYxSpi^Pz64W6JAaC7zy5tl31j>UKEntEsr"
        b"QzdGnS%G83>{<Jw7&nF5OU-qoSDUoUG?WL=R?P$28s^Rv;}=rnOKbPEtrv_d{r=MZUl(|V^J*cwuEX=ImSdwA1EIu@&t?j1S@i#S=@AR"
        b"Y}`QP&bB6jr-CaO%O$9Im6;H-zOYOI>^Md#R$N|7`EJ$XnVr+krp$Ftx(ET&sUDr!Ul;gA4EceV^qSA6Hw`9@UTU-q`SEBy(;O^fWAs&"
        b"F$e3R2o(<Z$hnA@|_MllZYADHMwjG!OreBgVfzO*6h|>_qw*^!t;x>s(EsMi^o6OS-Dwluw0(XMDIU5G|m-*D6IqgHQuX@lMeIJ$jAF4"
        b"_#*JbkKZcNXUo&tpa&V$>(#;HPwU6%<pxv19sZ}xg)%YVB@y*HUZ3EI>{%snwfugA(0zF9(>#bcO9PZC*TG5a+P(Tc23Y=?JxFbv+;`r"
        b"c_I_Ab{q&2tW@U)=_x9-)|7|t&qvPzyo{2wfDF4>{4~ek|Q9R6q{l^V$?}tz4zuK$*TGGAwFNICxihq}y{__d14l2N2r+;JY0#f|!%*p"
        b"~zLZ34(ix*dE*pB%nFW@tcOz+Fkqr(h?XHDd9I54BAm-4ZC_mF;%dAQywytuNIAt`n5#}!?!U5M`dXz+T2C3yH?g(GTna<j=3U%}nV9p"
        b"{<${<!fbYxCm(znuLg&-M+LkXTXLPTKA{os7?SsDP%q1!={+Y0=m$Gp~;`S}NCadnZ;b<r{KL)iE=#^(fIdnX_r_J5elG=eM!$l5P*nr"
        b"V>`eC0nPq{_K0@<9WLzZvV=TxS9QOKsehDgTy}s*u4Xwly6W~WEL=k_&j#~2SZ>F=a>ES_l==%cZlF0;s#$hJim@cr2>r3v5AH8`Pxxw"
        b"7rJ8v1%uW}islU6$eKbts92mfTd%K16r}bzQgG=&i7tAk!S0;QuS#x@io|C0Zfaw;rbMN-V0vCsC43{IEhuoCIebcp)nr=VVT32(_1wf"
        b")72&j<)_}(2GuBH>+zWNcJ#lC)Yf<nzAt$U4n8pdHSpK7-K?`{*GRiWfQF2A~NHeL<x;m&;&`cbJx0VP%=sw#Hc)%#vdD!i+?HNL8ws<"
        b"XP7jHjYareuzw)8A$TS>>k>{P<YUgmoIktETz?ATm9&F$NdV;VY(Yfk1S8!}qMM*YVdq0;cO*t4WO=Q#$TP<hyCz8a?zXwWp972ly1qU"
        b"=g~eci_TNT-Ect8+AnHWek0mZbQg>u_xp?$n#N0C3S!#%#KL|DwAw^K#7R+J+d8hsh>!TGkb(Fg9kc>Ac5ZwsR+QLr>zy?^l<yuaOdxF"
        b"*<(eA(ed=ay!5G4)kF$^rQD_hKzvUM-~#e{aU?Fq~Q!0C@!ztGu67J2Ar#ygF&``pL*E#+YFf+)$N}6XsDfaeRDSrt#0X=SX()^?|y4m"
        b"UfusTM*{Zs3-bqBNq5!y_)b&diOqQVph)`@@^h{9X@<;?r3H*X{z^~HKkaJV$k_gK-g`j%#I$$o`Zat~t4Hq=?2`x7Z8c7>;lMAX47T4"
        b"uReP(4OVy6sV$QV)K^=m9Eh@QE9<hD9cguut$XYv){$+Z&H0_U{kMA#8YZ*T%rV4jf{!|A>iGQWpVxqB`5C1p;eM<fD4;Re!KgUkWw~Z"
        b"J`{l8?Tp#Lth1_P~+Vk5V_vbjAcudFH&(KIlaou802)L#t=M>Y=k#V7w3+17xG1Qa|J8ySa5c^e4IB>k4z{xh=eMK_Qi4QgS=+;_9ElG"
        b"nlSqMyBrNt@`Q;OjfM-~YZSeSSv#yV_zNM?zIG>P9-prQLLZ&sHlJL>gd-OCk@dh#Vf0z*Y{Ztq2%P!Jo3&+WXg`8adNkTR6G4(N<#@6"
        b"!jf|WF{@cH?f~uy_wc}SX|%`VlIq}tCW;^zb<|JyyU1VDnEMbvL$(i>UD}1_U?Kk=gu->^m${qmBYtLrB}g0+n(j!=KJXgl=QUD1;hgV"
        b"Yyy|lH>G5$Rqag0B*tcMb38tmVV&4&?cLs~aav@s`Av|v<#fFItf%mNx4_I>+;E-DrBpTFkEQDJAG-M$@AuYC$;9J@BKO^FWnNQcl;G="
        b"VaniT050`8DBO@v82mh@!V&Kb+CpWz!u~8Tl_)D~J<nUv7$rGXoOW~=8xk@#PY#p*86&$pM1chnVHwF>%TC=@|y;evB71gyLY7YiBt4%"
        b"VWfK}iq-cKc@wN+iF9Q6y07puDb#VtQGJ=u94g`-WCL|3-vU3phT_s5Zadv^;-`ugoNMoh$Qhbtp!GM8Qvj8AO2egH}X0oLS%oXz}aWX"
        b"T}(j492=Meb_vd^gcDs(Q*RF<p(ky}2fmbq(%WR*(31JEeX6=F^7R^$N0W-@UV>DL*^Gcl1kI>IK)81!XfE2iq?DIpr8+(B533^ILIs;"
        b"(@9(A>{tBa5MdazV&}I_LkkrHO!je`#iVD-Q6HY6k-sAC=e$kSQLi{o<KJ4E(r+|clX=%(btdk>7JSH`7|^CW0Lzl=d7N!=0pF2y=qtO"
        b"s;hR@Ro9yDy!dU7m3?Q){{VD~8KbolW*4DDTSx3>{X-%UT~8`z|GPvWrevgz?8@9Wq;tT_QheMNbO&CF&7#DkR?>_Y!?9e@=J~%%1om7"
        b"e(8tdHT_MmE`tI#aL0OLIYU5ENu(vAWJ?+hS^#1CLkd)Kwq1;w;dD7#m#y`MLQO#(5aXY#&g9;<i9>C6br~@U^AE8cKEOrir3S(qLNYx"
        b"3$^N7bIuRR6N7Z#B@iA-D>FM|9X=t!qio~e5^s-*lMA25z~sGR?jC7Wuhq&$k{=&Z@JeHPmfEqQ|i`_dmK*%JL&#SB0fGDJ+ZfFRbW94"
        b"w;Nj+Hq5Y*G(K=kh573oXsICUWmC$K4v#?=-GeEbdiS^-+-A6YILC+^}DLyqzaK&0p<D6^w1nTtb%*6uB1T+0jMW7AW~jmV%&p+Xi6#("
        b"eYII%`7;{oO6DdcD)ISisn(_D?ki-<dJj4n;4(x_bOZG#uTa^o1kS@Zii8<>ZxYz8dL~O*UVUa4)W?iv8JS{8naDZG8c)s-a-G4leCqS"
        b"U8QX-G##O3E3_fb=5AKtSd4TL4-=Cr!H5LovQD~@dEQNDAMD{yP|3mg3yJ%T5CMv;$bg6I<E|KhXhcI7YZ;^NP9{Mo@pSFf5n0{(W!J)"
        b"PZT<FDF$ulGZZPZ>Enb&gZq;DO@Q#n({Y*}VvGnGm@S(nE;j!(AO$rQhaJ%~3dv1JO_GeT2`LDy^-(`&nJ!NfUcR7b&Hr9TD{(UC#-5<"
        b"ka&0%TfO@BMX{Znpl#L_(oAWJExUKw|6sn6W(n=v+7fc}<o|JrQDVY#(cJ`k9wJZL<cTg|)8?Xd;1NJN=pf3WKKW-|Y79+I@~O}6Kpe7"
        b"Z(eD~Ik2;CmmZQa)$%HclOhrID{cL_smXf>zp8S6@;&xP*pZc7I!p=1*slB7S~p0Kb281}jMe2Io+dLv6^Zd3nurI}fL*wem};%8t5W8"
        b"w6NW2`sdFdtPT5zQmWW&UFZPRvXIc{;uSLkzI3&#+f7vY*(DXL5w|bcTQC5>8LBHT{1;R?~5zJiN}bow5u~FdL`yn_WG>*dg4H)BfLB>"
        b"42dvG2CCAJ8e=bSfXTVRsrezGjfay@w_EBI{NauzE4AKSyH>31v<dJHMKs@P$*x`11+Ot>3jHG)r91S!!Yr=?p$>GPK}4hb@o}*1^i#("
        b"9b^<u)Y+NZj(4cc}FT{kf@YqDC@#H4$j=43k9&uRinrO<s1kGwO%SmtVQ8EcJ5}=9bRE=23nAWN#4gqr*uXEZ}Qwu&mYsA%M)BD$ylZ)"
        b"HkJoYHg9ay#Q7`7S}6Nggt(0s6I*F*4fHZ4cSgDQDv_4p}9HrTwrw=uVTys}T^BA{mQndzjX5Wp^towp1W!7E|2q?wH3ip=(`21<56sJ"
        b"yiYkaK4!c0j=)&)Sw8LAH|AXAQ{KopZfMEEUmjK^|@#OM6`NH?2&9+IL_+x!%Oy!WLWHyqfo84Cv_on&!%MdiQP%Gv54Rp%7eM<oU{{?"
        b"_I8rfZpC4wf$!wC$_&dNxq@etBNyFY0Cu{yMkZdcxeNlUmI#a;Q>Ma)TBn($DepGpC=l3^-^0^^G=<6U~FC7GuT2?Iy`g14Lyu<C>d(T"
        b"+G`X6D1CEz_TUI<AYT@j;1+C6epIy_v%ht`GQ%jkxH9IDhVK{KeA(8$szzY@{G_lJ?Y-tQ@3Ks<6O)LgYwf#ui}YRPS=}i(0hqA#_0LT"
        b"<4K&aDtiAF<UdxoNqTJtjsAwJHSK505(|KjN%A+;JEwW00I|$}Gj<Hl#PI40DZv2t&wf^bGc_K_1zE>w^M`37@rTd@9K+x3Fjkbo@uGx"
        b">G=wI<)t`mTWEX}KzXgZ|?{979A?9JY0jJbX0tGgbsNI3!XBHQXW9S0X!B%ANZNIbchtTVBP_BGiZ!SMQY3DfgMyuo<*vJs7=j?a4Z8{"
        b"lix+3#=>ee-6Y+x*E}Mjk2ehWz$T_tq(I_~ZHCgx3|NANOWxTa;f{a&o(V>itta{@q`-*$UU+OD<YITvh(En<w~}*{p3Uu-1V$9Qj6SJ"
        b"6Daz41ZVM>(N6~k#~V9sW}O}sqZenH|u{oAS`CE3Rh0w1{-wZlAmE{%eT8sDe<rL{dN&MJ?`BZ_?O|*Wi5QYjh6K{%vUS)FSoLIA?e?6"
        b"dz|;Nzowmsp{RccZ9uX$o<AcJzWi6)f2qD%8WLc`|NC!%k2zvmJZ9k6+KmhTVae)In}Po31lHj_6bDc^{c9+#rt|I3r{IH?dt|MsS~nE"
        b"@sgMf#<z3h4-^}}GcWFh-->O<!LT$ldo%FAS^z~n-Q~z#x-~C^2_t;-EJhIA|;`6`cw+J-El!5wxi~XnH{#&$lW9rMz2M+qryZ<8&AOa"
        b"jN$+k2j$FS{+S!;kS!#b3#;GEymbl5|YHapi<N4|r3run+JrJ69dxZyg6sz>*4)~<LAQ)}NlSn>GgiF@HzgC5x{DY|^W%72Tb8*BPcx4"
        b"ztUdrBv=K1j5g_>0}bH;ozI?5~2)X9n8+b}gz4@^N|KXQ02YxoM!cqP(SXu(IbN%vvW9L-~_cIoM=K5)wXxn<^MjNzAT}ik!uiqQ)9hr"
        b"$NIB(F=1CS<qK6OVEpLl(hO7aCkhIIv;|6k*S7hq)(p|cej(ZvFV&pdstyz+;iSDnry_8Vf(R0;?(_6^oOnv65FM+){1?8U~qa!K%Ek*"
        b"aUvQYHK`G6=_&_rxXn2*QLB@<7<Og9zkMDbsH@St7si97w!RV{Q?c7oU%WRrf`oVs>x*kS`_{4EoorUFytUz^v+Q(sd33{g0LzoEZl76"
        b"Fl6xpE$7}$eS`O_>+PqxJzdAI{5YCHaY2K}9U{uCtSw@zaQcjoEyvP82_)e~AVa;!&6ZYjD!$f$)jB!;G*gLS(E*0%0Tz$9Kuq&QD3|?"
        b"GSIMCEL<hDBH%Fd9!{QO9Cy*~FE^VT^H1|e!GpHSP&s<JcP;QjGUfpFs;cK)NQ@pIZ#MtTioEA`YfhOAWQ1D!(ksA_~Rs_oKrI0+0#H?"
        b"vMlbk&H9Hrw$V=z5l0M=IVbv`b(aXQvHqnDr75dz-A!1fQob#6jP{OJAR0vv!s_7sDuuAsC<bHWsuPRt@=z$iDy5vzu^vj9Yof9eaRB$"
        b"bj)%XaOy!O!_>r@%O6FcUOYF_rC#?ZS#XuwY>Hr1@57{o<=E)YC7%p!va+?)sgX?{-6#DotZG2Eqy%>UJCBc3TQ@LqNDf?Iy4rNhByw("
        b"M*9yF+#v1fra1iOq>PahbI=%?Se<IU#XP_EY(?mNr-TBD{Keh--14iWxh5ntazDgUwH^IoVEF-Pj}S&XiS76f7PqUdrWQsTo?+HOyHSN"
        b"jU@}fBn`P8j7lW1-(a7|SG|Esx$y`Gf9au=s#I(l7#ElIa^riV(Dey|UBz``chHWwGLPNsF2VB|75J#RfAqr8U5Sz5&uXxm+X1D$Mv!}"
        b"j^e*aohZe(CJr>q?4ArX7YTuuvRrcc%?ogG_Z!;t+(L(L*EH*P}J4tPpgZaqXkZ(f*Ku4^kB4Cc843Y~??TglIzT$j|Bx9<)W_^r+qrF"
        b"SP;yTNCq?oCxRh(R4mt2W=}w(2Mi=ZHRxBJ2xtG<0mt@pMTg7#=A~?@T-mi5&$1E{S84&n%I@Uu&fF$Q(hXzxQy?GPdrNwj8PY4t&@1t"
        b">$s|#<8paM!gSPyh5_p-a&aa6Q+~RTlc{GOB9i**?U{GP+YrO_~r3Z<79~u`@uuFc=MIfwyPb?totm<@@Cwhm0~{rye%00W>}ueZhn3K"
        b"%cuH(_?}lg)UM#;I_i|us3Ln!=Xc-BADwRtKDb|v|L*<uKzf`NUfK;l(zvolL>vBi`r+|I03gyH{O{IoCftBV55y<ozH3I=ZB9&MXmw&"
        b"LX3O*ZG(vY}c~6)txRdO^$SqHL7xEz*xz@yd7P$>{GDmA!4^2j0H?gRO-7c<27n2GzU>r%qLwkYARHu`{_&DeSw-lbGQDIT>X~VG;2FM"
        b"m>U4&F;YY{UE^d9?TVB<o^3Vb=w*UJ2fI%#8-BZ4;D8!cLW5eP{cYJE1IyO*C-z8l%3|8d_bt9(ff_6c7_&3OT)bx}4VWvwq+9_5Q1z("
        b"#QMjKDTay0)C>@{7{|@g2v+=-$3`iQj)XK`7q(>7-xKTw^1A_-f~)8~^K@-;PDfpJ~2|at!%zxTcwF!>8TK-#wkL%l`h;KOL!r)LiUen"
        b"}^mYc~y{xo6jBpwm17neQD0}Kj+_nt3Uk9cdR!w-v;1#)9rF=-7vpHL9Msd7W+Dt7QCRrUPLSLuhn#^;Ev3_5n)DYfNn0#+TTSuyVa23"
        b">Zm9_?i`kVkj^kAT%3U$cU)!bXid%`LF^3=yNgY{gr+f<B5v=?PdAzda*ggI&^9J%LVJapB}RryUa$Pm18c=ptqs+IQ}Tg2`*e-9DA1`"
        b"wK16{7R#;38`Yjm^hh5<BGwXF<dM51vdIV2%mBw{zHm>&{LIHFfyB1Hsx~YaB+?z4kXzfXAnECQu!l?LmcCR2b{4L}CYFW<GR^zFsD)9"
        b"~zqKh7X{^mb-BkPLV@!f^6;<gNC{V*B~O=o15#Gx8QL{J)zE{?@iXOZHCrC~_8DmA8nHpEIGXA45B!m$wL^HxN3ij^IbpJ<8TQz<!v&n"
        b"jOiBt2z6wwPC=ILWUXy?Ia7kx2_L$8uLH2G)2#$e&F2mTPRL=AAzPbCdImDJ5^#HjR_3?EGP$mFiG;`tbr_t!tNNaX#d@Jw*2dz+XCTq"
        b"z7H*eeEOTx3Z~X`^0-KTR(7DG0t@+459fZzg&F0RZxAE2S41HxmdaPNGF)LApMZB1^YS|N=%WIr6wO;g1MV_i{s00(pZB@hUmxJ0+08X"
        b"i@Ixw?e)cl=nMvo)Hd?a;xf}8LLLJZmu8VgC{{fDA><{XFl@D2lTA;6uqiPMso_WjF0?>vf8HakawO)^BFdc6A!8|voEMD`(XPuE1cE>"
        b"ICb=SWE2-<Mm*o$AZnCuLiGG7SKG^buKhNgo0~50Y577sp=7;1{ZMGT(57)kApRTnAltmp5{%{@a!R^JC!$PO3vtF={&+wJd4vsRx=`O"
        b"Q+qoM11zf^cU5|_1hMNhkd#&5b~;gAzeH|Wxo{Z4edH<}QJjCuQ>vHDQrsy$`lh|runnYJID_~zn6!55>L@IP7qpVy~HN=T3Aryo9dOc"
        b"tXQ6;Dos566O-Vb$12yJH@V#!*5MtODBes-8q%PDELBNXm-`bJ>k!)O`MrN%N7Fy}1i7UqzKKK23fy%^7U^p+%54KBtiWp`uSIQ5lRvZ"
        b"u8XafJ{CCP=`=L8m?{n@lvXwU94eD)u`<F4t}jf>tIgWlxrg;opn5&bD`A78nmuXD7HrHy9RPyddR$gahsjzwQM5C<p+cYcUgbH(4Cr="
        b"zayPnIpl1#rknRY!7%`4-0dTtl*0?+Wk=|QxY>*r?)vHS9@Lb0Oj!cv$TPDl5?7&|mvdYWr<%wE>=^dOx_gtNA)xuT;L_OE$+72@rETi"
        b"z9t~KJ1Xx+)`1aY|?Q-uuQ`hCMYCg1#Aa11R6Fb7!eU%?Ru6$y&R3G^Co$zZjr~qF9eSfhCepA@LJ1P3y>dpW56aDA?HP}^=!PM{$=p3"
        b"%?!hip{GBW)rPE0M#7==AV-W&~+4vw2|BRo=I;^}F;SgaHjhLRDpAqmxpa0WjnG__~RpnqPFgG?+V86$9wRe~4MAxz*|O0U~vN^<4?m>"
        b")T%D{p-{L|$&HeDX>zjC$G^G_#U_m|PENohx}Qvws-r?CKtFK;z+MlZX*a`P6Jd<7mY+7Bn|gNtI?cJpg?0e9uBwx~z&;sEOw_6BD%A>"
        b"ZQ2eM4cq9h+j<)&#?e4By(7VHA&y6ijB0nUO1n>bgw)CM!LJGqi6&Tj%lP5D$3`Zu$2rVFRvlDxvC84$!GFO$?~P7oa&Z>UV%A<Wl})M"
        b"QI<q#B&ant+t?>uRz|Z|tfdt2D_B~DH{m7H6C+cJ`m@$;AsoZTYGL|VO>D{2VE7BvW~em&iCb+K@2x!>$n50q*Xy_N57~TZ_L0%E)WMS"
        b"vPj^}$n|Hjei&|gnlRY%=W_!0_q{07?)Awq2R~@QAI~txT%oyD-H5Jmc&f9jJXF-@6ap1*3L~-$i^owjG1H7Ja=Q=&yZoDniTw<X)E8^"
        b"HNV)%Vx8fxRnzyw8Hx!;wa+~hV*yw-kaj%!3TwN}h`4$&PrmCiLK3GgNv{$YEYdr+xw4=zmX%@6qSyG&b$XWg)`K-DddpZ4#p&5fLNA~"
        b"#sp<%4=7<V;>G9V@%)+df`x&D}ign!OxdX*jpA^J+}x*ZF{~lybXuRM6Yvy_iYvhQm1Kn;b$#3NWP}<WCQ|1)4UTuw6^_Y}LASqK@TZ)"
        b"HbcI=4`WQMc=t2#@9Q~ABhg9uf4k}!$w9|!^I=j;SD3*q0Hp%t=>aVE{&hzk0J(d*B3^!K$D6uvGdIM{VV(0-KTdDgz0#oIvf2<%-68R"
        b")C59sLO%B^^12}O0HAi_hiSDVT^+p9#}O%=|EP9P015>Uc~$<XcTcpWgN1F1I3~0dZq34)<4I|;O3@k!Wea0LvJtBZJ=MN&a!jf!)Gqe"
        b"sl<gMakp2ghyu&s{^j7UfzX+i?Ql{10E4j}CN#&BE$fo?W)7JeTjhvT#mFIw&xXAJoObZq!#%E+4Nk#)`>zd)PkuE;&z8eW5R;34e+bv"
        b"C0c7M_(gMY@a?|UIP<vQvop`HDD=}SXr&S~lJZ+p4dD-|1@kJ@a(^siqXZ-Dx|lHWVdNQqawSxFz3|BB;QZfbtPCNzEHPyO*PZ<FQD%f"
        b"FG|?-T<g{BGJPT1^);GB837p~+bx(lS-pW*4zC=+Kpm^V}`0o~m_HzA`s(p!Y~xH>&N)?6Tg1Lj*Y`X<1>|-(0xJ@k5cIBMv;O&z1_gq"
        b"^xWiBcl_K_s$pPVA!26`zj5^eHGJhz27eNo|qzDUWf3;sD%mX(i(t)moP`@3oM;@v};k%rgdvw1d&1NMxZ%PO`wrV6dFCUAjZ+;=T@nA"
        b"r>jZJrgg#6@E*3=XWyBD78f0>rdBr0<dS_Hz;9VQ+3tbaj%G8nN;fmS=gQ85$wJG}DJ5IZyV$B}T|JzOhxA&{Iuhc*={XY$H~^3^TswI"
        b"Nt5}jZ%_@7Gj&+KyS*CJT&uwh>wgksctWdX_vn4&9KWi=OgB=Ih<M&mTV$Zhbyb$@C_oimC|0siXM=bGAeBN2UFlU0_YSRg|s4rhj`L_"
        b"cLhs;lLS-#8N$+UMXznZ?q>qcYiKxjx?_V2$5ZUz}Zr;IRaVb@B#I?VrII5F`>-KIs-Dy*%LQCvT4<Yb^1yj&<5j4DZ|Z{so>3@dRG%*"
        b"@u(&Z7n{C99McI}{IJJ^@bkn_=QvY(Z+(aZGD=0_1FrIv6VV+=nAJth&3Sl>E8pqMqo=mXMsp+t+0g3fsW+_#=#3e8f=;-^o?1?gw9x9"
        b"*HLP`ix<;m;r|BzVoXZ;@CKhOGMX#(yBR+{3@iA0uLL)rWR;uLVt{uTjh9oVj#3Ne9VV<J}7(SSE;G?keS5FoP9yWo}p~*;91Ly#_`>y"
        b"sN^4C<qa5<dMhHI0{t`N0~51L$nR*vTsuD{Z?g>5$-D|)4a8)fZm(a(m6j=O{H>L>d}>2SUU|v(u(80d@(DJNa(8I(<%*Q#PS7#l;a3|"
        b"{cZJfV!;OoRN(3F86BX_0N((qI_cYv*vBlFEQKUZc;Ht3dypNIIxPJ30Bs;cyi9(*883X2)#<_Cyyh%3E!?7rOSB%R%DQVK`W%ntGo(;"
        b"n~AG_GHYMbicB&gg$7N&Jyzb9B&Yu>USj7|>()Gp*Mnt5`pYpM}$`y_{sQ`m@q2c@A7LY&=4wT#Ad?U^XQ3@R?b(@H^YU35g<P<43;co"
        b"-O%7@Xvxruai`%6Y+bt*TvttFsB!)H$mi(osJwUn|py9JJNahE9ubHoqL72W)Gd1!6ya3+}Dx+A+_hfW}91lU=&N(UK%}w-UkFJOr<FC"
        b"moNO(zwy?{@`eoelKU?Jmy5ktSXFbOy9UTpd_M~&q9!#SAG2dlt0ZV>>Mh|#K9WU<G@{y;-|6jG-%ias2l$%eL5Kvib$<~j!GQKDTqK1"
        b"PL;g~iGF}h$dn(e29hFkUrvwaW6F82o<8A>NBz*+l>7&NWxrH5M$O|AuuB3~O9jwJ(J}SSv>BohAhHNdjD#^NM(Y|y^lt44!mSsUX=q("
        b"=7arm%SFZ~UPHIC=XX$V-cVnR<ds*e+AJk6=O7c1u6OCC(hq(PsyRtID&s#}m7oXQn?Pa!0Bl08TO&3Q^LuWRhVrw^i9$OVvl;P!&YEN"
        b"$_Q{rT8FJ6XSHWwUU1N@;W)gW(DIX~eTP%Gxz?BjucCrWOc)%eHig8RrmmlY8BW@`5+TH(QZtL1#Hcc}(4?cU{<o{7jh>fx&SVy6YRA-"
        b"m1)DakqIcye*#n=BH|yKT~+TuP7Hp?Ag2iJN)X3G6r6%%tIE$!lT<J^t$c*zh(vV&Vb2;2Y2*a9Y_Yf{rPt3iu2{V?_Z^hy}?N0JBm=Y"
        b"{~>Hd*(Byjai0tlbBVtR7g@a$7d(>n&YONbB;ubo~<r&Rj1{UEiK`)q_BuSw>Ngh9yzO9eIb46|Gr#FWPM+*L@$|`GX~7^0@)0#G-4UE"
        b"9{olWMPl*FH%EKi>&<g?-N8uJ*s4{$r8w*jwz&4^s|#t`vu^y_wr#xVNTdwxowxQuoru#eUS?KCv4*<iyBa=*+b<@vg{tdam>*f$c~a8"
        b"vi03zeFVm;v5&(SH^hh@qfo`OYR>0?)F!V}7`Fvh;)e@GG%gb*d0%fw~2LRQ>H!+ip@{}Bs85#w708j=&uSXHdN?f)?XOqFOl{7c<m9$"
        b"hDBMe&mBG~$u3G3bvN@03dO>AHTwfHpDrLvXu?>=<s;d`7X&*F8Pox_>+JHS-i&~$A(Zn&e4S~TBTUxP2EW$+$<K`o7B@?rG2bO2r|>&"
        b"^m?#+yw7c`Ss12+KC6K`rP65WyS1YFJT}<p@J#8m)=U=hdkwOvKvY@;0&H#a3>4(oU0J8EFd<ML$FOCb2K8SU;u=Z0??rJWr1E?JEDNx"
        b"D{Anpht}o`bhVpLF}cO@Lf{9Xa%uK-5EA_!gb3`nQ(h|ZJKq4vs898c(hv;f~C_v_PK9r=&ruq3U+UnYX~R&ThPTmz`6HN4!+;0a~+ov"
        b"+tO|7w3~tq-sS6e2N<qA^+RC&Xu{ceJ@A<ntAf~T-{!}}q2_^J3a5FjkK5leUePqO&^l0AJ~5lO*odqe%+=)glugb_leN`q6rvz$C@00"
        b"`oRUH2bx}|UsLh><O^k%&vZI4b`swumuhavErM+sm$6z)hhRF#p8$u4U4Eu%405$!v#vfb4-|ToAYD0&=z_a6zNKfjYU1Y8p0YVdoh;6"
        b"Q>w~(Mcj3NQ7mDyWN7V@hylr_l05|&8ON6A#h)t08Cc-Aa2+oJ9ti<g6Kkh<*Hur^78CT+#bG1~{m!^?7j)p}53XpHuG`$B|cox8k|x;"
        b"AK<c#)e_z8TpN@~lATT#WX;{IMfAv%BZnN_k=&o&3kP!=r?DabZ0y13lU{LMQ=erax{w&>z<wveHW9L9vW5c(s6rB_XpDa51UO@K8vB@"
        b"HwK2Do>17kRx(J_$jQRo>tL|XJz>&<&TY((`H^$<g2LMmrs)^y@Qq(p!|m?d2I2D%G>mZim7>{b#<w4pn1$7>1f9dwM`CAOx2<0YUjrX"
        b"W|1|r>7}t59;9CiYt@(P04kTV$nVqUK}%Zf23tNScR@}g4{Le_*5c~4)byNYhh*8vR(m?}q!bHX(Gy$bj>)bP#ziMPSDMyLT_dYe^-4x"
        b")NSNrA*X0{E`<c(4s>F{=r84$|?ISEH@p0Ls2>&1aXww677-lSRjbt#iBpsF65QoFiXO<;PhKC~lfEzrq$apvqHZ)7a>ctzW1@4$fmh@"
        b"PwJT!bAVIG`&PVGt2<wv`YM8}mmiH9M<vWOK$%lNYwjh2JWf#j%pZ*Lwzmd|i0j@e$N0+>@d$6OnIcBI-pzqz&4KfZp7vUyrH+qGxB^8"
        b"s1gNzFv?b=~rgReSM<|F#&$X)hW)zOR=CzD(|}T$Zp4-{~yhz6v@r8#3;Ojy{)y_pTO6@4f!1-&pBcKk1=n_#c1o6hh+SZ?AD_pFZppv"
        b"kw6}UQ8Pnb>M{5_8Rq2n*cVgsx7pl2BG{S<rLUrt3y_&XACG-Ks>LxcrtCds<ohA9vio{YU=MyozL9#Oq9fIROWBDjHDQWu48vtd|zmE"
        b"!`xBU`gllQMRMuMVRMwhwX@V6yy|`REPNLJJmK<SE&J)%^~EXVp4Hn&?nhEs1E|_DHnUAsHz=&(jF%LP1@-OfqEgL}iYu9TNS)dSNQd2"
        b"4h|6}&EW}SLb#V!0aA$gF&f4nY@T}gN=mUpOg}GwO6^Psje^*l4mejC0=l0?wx2InOo`=5NIXL{jJlxUsxIFyeV-mg|R$RzNvohK^<Y8"
        b"tB_;GtU4uj${D380tILSi^uMV5RBIyg+sR@vnf-&(>cqpQ3_Ib}DtyPqm6P==pC=1CSfAOqwP+4h|&i&X+Z4s)Ia-$-XUpdMZFY}(7nk"
        b"JkTPX>N4$TWTP0Ih>wE5vs)M!H0GMe3UF`cW~nSd&rcQZ=AU2r!A(naOge$F;-3rI?K@;=0bU;DN@su{UFfA!!e3Hi!i!9P5{lNYuqGR"
        b"Ja{i%_+-?X*>x%Oib;09*CG;DG*$58^||E>FLl5+e5x>s^Ugoh1^E>K08pR0L+oj1=c8|Ymu#&5W1yw14rj3iqS@yhf8z8wLy{yV_IH9"
        b";MZrI0jg%Na+thg7GgIVfr@>9m1B0dV_JQJ^MW?P6ieYjlb}al?Q7pTwa*<FO{umrRvU&c4l~oOV`o_kelxVKce{A)@@T%^cAgzSIjBq"
        b"kaMSI>9n?-5zK+*LAF1b;$-5a1g3)pX1jx6*h2}govqDKIuqLk{M7gF)RSJgX1=)zHt4YgM>PB(Y2H1{eM{gQ)($+}pkuh7<nnH)CNs^"
        b"fE+kdsx!-);qJ}_iYwUPH;h8_kZ=1<&D6J({Q&-7WxyMc2TAKg9Dg`Y+YPj$j)sgt<5%9)0aibd%Jcc^}$9Naz+(r7v3l0jKnow^{cEu"
        b"C!@r;b@NbgBVJe(jPuHU$+ECt@inHg~kk#LFw~*JmczggT>;KuFjqE#C9W?p@&<vYtJaKM$uT2!2>yUULB489>glE!h=phm|A?1eL6Hq"
        b"Q&W-l^$Y`RCCN@!iKL0V?H3et`~2bTjo!0)uR*!dVg*6%GBh3x9}dyyF2|*J=VQ9a=EIZH*WR5HCBN=UnE~a_aFHeyM<?6-`<RS5%>aa"
        b"A8q?{rJ<<x=lo@H+Apav0lc#U7^dQBog-cJI(~O;{U}3FT%>pmG+_->DbLJ+cNCUlY*rC5OT~h<TkLW1=?Dlmdkw4>`&LN_4t5*VA6sS"
        b")Ys?8x>q*?vI3?SlT^u=r6Y!$SbEiX_l4ACrSDRk+rbfE7C&A-|ty2n6@N#IMi(KJ_oIL~hlM`wIZ%QLnIj85ft^tQAs2rra=XC1<yLj"
        b"k8F;4SrwCNB1v-@K<oaCavUB0<|L^teFE`8@Sb$!<1g$~r+)-iyrU%6uJo*Bt&_qV-eTuXT;ezEoKNyGNFcj<M-=}xVQd6Q3ix0+Yb^M"
        b"+&2ZIO0?;3E)VxD($s1@A_TOqb6!qAREkqw{5Xz-&_`hQ`ZZBIL@GtD4OPSiXr4QOJ@~h?bmcP>V52kgDuiS!P%xqe+QgFw~RQnyq>zw"
        b"8iuq);E}|FC#+8h3T-;giUEM7U{ODL$jXtt%>&b^{lNI_0OJ!m&6}Xb{7LK06mJpG!mMK*a~_xsi%?w7POG7n7xHU5I<8<&5~!dQi?=<"
        b"S;{yglwB;2M~<1YRsHEeg1JNj<AgbL)Tr@TL%1u^GQf*)FQt_(<Z5cTNmlQ3M`+swE%JqDRUb1y_;O8_Is#vL=Ks+iLJd68%|#bTQ+(6"
        b"Qz%-6GMCA{6w9D~=PMV^&rp?|pBCJ!w=#HYo?)o4~HEI(TgPja$#(H|-AuOzF7vU&PoVfvF`s0qPV-Mk_7<ZOt(?X0%mE6RiAP)*yVGt"
        b"kU_BuPX%7fiX(4Iz<%!5-4A>k=k@9$do^K;7BiH*-cyxU$o`))m<kw$F7(ku8RMsrW404!&cg)LRRg$fXlCCW5bQ!-kWML?hF0m!K0pv"
        b"7ZIXS~^v-JkACSdyqYmJ(Q4&N#{u>-L5x>IXCntMh5r2(Cv~n)|#aDRg3GZN&bf%^w*<)xqZigD+F1&wgC?h2XnwPlEq>Y3KXi=A$Oj<"
        b"Ds3$J3FYf;nCPE(4#hdH39y3X9t-b8eV{f5T8$1A)<#us40(XL{qIV9?%}?$4VOaRaE2C!Q{xK$(J)f<hJBJ;q;c1h4hL)$OW@aB4A>G"
        b"-K<y=^ZR5BigHe>l8m$Z^?;~zl)$JJcXbe%>XEu`Rt>30(ypmT7qiKQb{IZGyU^x%{3FHzQ_`WqVO^Ya5mgFb&%(y1aRXzZSeL#UcO14"
        b"Mg=8a+5_*s)sWIW>GX?Ze_oksLr)=o(?s;P4sqD5l!Y^!%P6@fEP2|tMc(#>$<0(%%s{{lccwuelh>BL%MIRNZiyRN7hCwLSh@BaQ4fY"
        b"Lm36luZX1dlTn~&G@FyQtq7U|TjI|;^bK^NN29_NYKVc6m01Q472`rfl0j?$k8%5ti4jWLUfp*?R>@193+C`Sc5)Xx{oUyv_y%iks$hM"
        b"Ge7{^-c6XTTzpfj3DPSR-_^%(yCHkJ2n_-p(b%u9(wB@L5;(s5^kZ`+S%yBKr5?INSE}#o4r6hrUP52oD0Jj-ksf`>E%3#hn5(rEUDse"
        b"t0$8P#F{qzBwUpI&SOT;E(T>g__AGY}<9!(U-UDb#wgVPd5V_&Z5i=$~&L~|6qGvSJ7xqeQ|e2;WU9-(g4duKlJ59T4{S0JRXW^n~6;e"
        b"qm!~h!;pkoL^ujt9TSR66+O>kB$mwy$q@yOV&sdEp`PexRZB^^DS#~UM|t@?^QDB6-_-g<@#^VdZ<PLr$|-{`nYZu<mQk5E)?%^`OjbC"
        b"!0J#U-+}lKH>8mIoYizCT&&y?xmvO3)`2&dLq?`#Zq`Cl=GAN2lghyu2fS{A9rQ){ep@@W6n3wVfa8?>H3yUF1rrJwF6u9uG#uw=H_(D"
        b"^xq5cW6#vGctFsJO8W<ApvTRg*I&%2l7esupps9Rag_=9SmX{G9b=|KT?YDh>^@o|$PH65w6@leA96B@DIs_18|w$0<Uj+$}Fnx)SxZ)"
        b"a}K)jD;)){%u3^VV1|WCQ4^W9`qn{4Hhr?a}3R)8au-K4ovIpuUrR94L41%rqMgVW702M@rZ=o}^<-$qh%ciY`tDIFEbU1kD6+)b?Roh"
        b"lt*Z7whU6k}my-w%${=U|_nt8%CGQH4x+C=7unzwF1vWSGWjU1%iK<>rO^guCuo>DIh2DWIENnn#7mwRH+&ducE-$oKtL0FglHN<Ct1&"
        b"v+PF3@RrW13lp2tUtKD>w?l6ZUiXB=W(VGq|6{1tUG#mVhc0Ahz*zs7>7|1)_&7F{T$+V~KhCg4AO;5;RxQqkB+w}_h{xGhXaTq9xuhy"
        b"5kyaL=h#m_`X?!6ZYJHYJv(Wp<1T!crspT&PQLmbe<4>H)PhEp8@*naR-F>qvkE!Ah(|SID8=}!AVk%>JP_)3*>!$Go2JNB{<#Ds7+K?"
        b"mt#&*rJODfn{XHT|{cJ!?{P3p~Hjf{VIP}{<pfO#FATLH6*(7S(Bx5O(szbI|yjzb~atA6`&@t&niSx@Y_JOdu8Snh50P1DTSPLXfz#F"
        b"oEny;3xscIN;9k<GCaSh6L#P0F;cJ4O{4OK>s3*f?>Hpv``+a^d)>`INpnbMNZL`%H%|O_IA?)!FM=8fmNgGjy%%z};vZzJZC!Ri8ep="
        b"iZ!Czks%}`>O@u>t7Lu&JUhS3Qkn`^Dp^5Z@*s5Yf`88u730Gq`fbKSLjnZ06hUCLNmNX1GY)r$kZ8GJ*&+U(q6?%xoJ(yZs}dvM^ut`"
        b"ukx02eP!l@R!&vl;<YB9a=8P4pPb~$@gG{MZ;;#qh_wGhiuz*g-S$sMQGvwUNGmiO<o<|CospFe{2cxET&Vgses{dpK>rkc6_M~q@aW6"
        b"5ESL?z5}7?DRx`Vo+yWJITKgyxn5MXzi(IG~>o3xls24LGGqrY<E~9jOz?oGjty|MWX4~R@ajxu%L0h^%!5}NEcW>p)f!kMA;bGf>#Ms"
        b"FpYg)vP(Nmtg)F28b9n5!Zf_7g-Di1@Sd#7+QjH8#9RN?-~#_5v+V6Ja$TroRO>6OnYZR8#vz_r>*K2-~L$--~utoa?p-3hf>wu)(D?+"
        b"7LXdrrbBRAcf=w;R#@tf`ag{h;v7HM(NF-YP0yY#lh(BC43((+5}Q$o0Y-(XxAUB*$=+eZMexsmp?)D&dTaLn`=oqw7vw^E$BvV2q+i="
        b"-on^0N<rT@Ttn-P7&Ou<|(Ett+<YcidDOO-ZJF{4{7S#%YilX<{ZeeGMT<nS2mc|mZ2>$Es2-6W_|mq>l4mc$X;#!K%9~3iIGVNsFa{?"
        b"CUg71zk56$?Fwb(l^!LBE!6ZAL*k>5`oo=*tj54AV0>(DVpcvs2@EKB7W2&1(xB4HZ}YC0riX0pD%7e>u(`ZZSBo=JJM3%ft$L}jbo~J"
        b"0+2@vZ4*O^h!*+w_u$;ol+Y5>oPy6#v-2R;|xD$U=kW1HBXwS&(U644C+;@Djkm5Q=BDyP6M;J-E959KM)+>nu`X|N*Cg+iJQ@lZxLe8"
        b"I7!rF$cH5P%2YHJ5-OK_{DUbWC}rmfX=<Uxj)wlt2-e9_8mu8(f2-!AJcz^CLm$7Zy$Lw~Y(<6tLsxt!5(1TuCdQCxvE-AFWdw=b$S`%"
        b"EI;Uq3#L@l-Iuk?`|$LpM2*6B643j4<%@j^TD%jY!y53&T+h)kOj*N(COOn@-Q*+m+SDogieIZE&i-D~=bd$SkPx`>d(0C4qsM(aE)Lc"
        b"|&~Ie7+^6GBoQTx@C3$u$0grG7;QEC+7j?@TiIe<{aGn{MnV`Rde?4<+bLh?<s^R9>-intiMS75drjZDY9NN2g#O_dRk3OHIH1S7A$PV"
        b"yijXk76Q%71SqBm?A^4?=p`OTb$ZjrXoehwp50naJJh+w#nyFtRY7Cy!Cc%(YWJ8TbNk4pT?>k0&i6}b`IWX5#Qa%U=r}$;y2}|j*6b)"
        b"Rvi5}izL4wFyku%=1t9AjHE{?_wH@3pGn+W#C3V-$)L4pu_EkKZT)$sDTL`nRu`=Xs2TV*u31v8Q4(v<6h1w3|6niKJyc8?F%No1ErGe"
        b"t-{YSC(>cubj5QH*}p522?_&R?5Ikh0>IGi^WSa=;;<=8FzQ%<AtTVgNm({okpM8p-)GuGHUKG!rc-`qDV=T%NBfR_F$%M4#RWwy3fFM"
        b"%inUa*QQAlp`^O;F@&VWw<wQ*F;83D>Zk<qayV$cWlX%1$1VIyAlm5itd`y<Y68q3yF1bJ`4tQK?QpE?T>|gAiAo5{_bm=)IE2TsOV;g"
        b"q4<Xrf&zhBrJJ}L!80L*npXUo|T$dO&0H{yt~o3IJff1haag@bRj5)<%P;k#@hV$nC%D;2X`tx75WWH59n}bobEg3*)N70+~w=K^o}%D"
        b"!9lM$WB25I!cR+WzT`WCuCkkbEv`N`zpwf%QxvC;X)jD^Io-ROyq+hF(nn}~43&qMqvr*U)4*`IQGsZhTbeRd3A^Aple1E$oYhY{3c(G"
        b"XE>Xph*DTe|*g*_c#>7f`eR)UPs+%~dWfq7R{Wc4CIaM7u?u#v}%U>e}JngKQffPy58m$Rshb-hll53;d072i>gm#kO)IYB2>78zF9K#"
        b"~Y2h=<&98>11fV5DAxvIf=r>KEeiq5Ib&TAzHl}V1FIdR~Tl1I<4N=!)Bk&t#p<i1~mJD4rbtkcKubrqykM=-*PQ7D_wEx%g0e3?<SJ8"
        b"X!noeAp%rFt%)(bq4S&)2MNK<DBpi%`4JG1A2}wb$SuKt_?V`*F}WOfME2GU~lh@EQtzkdD*SGD}1&afif){l_6+EJjCK&KkO-#vchw@"
        b"AueYQeQzTyy`Zl_4qZ}6Pl2%-5umihhx9WzCi^38*@tj^XSSqh>$NWKb<7*P$JyVa;~`=z&zT$$n+D?7AeBS3Sih)8L{!mS7EdTIoRW+"
        b"COGM^@@}m>Z+*djV&FCdJ@-}Q+XG4d=iJqeQ^)I;<mwrD8Kd`$zTiguiL#%R^4r<wn;b9Q`4!p<nvGKQ{hkW>c&!tS{JJ+5dHyyrdh6R"
        b"?X)D=a7wnH+X~?;MaF9DjzH^ZOv9tu6CX`UW<D0fP=mWz2PRjwIuwgUR*>p$(2{9WJo*G(!>p?!x5ha!}BC6)d(IJg5Ql5#2dh=T!k<H"
        b"Rn`AcA)S@}xR6h(RZB>4yVV4pT`vPGx)1COg;U{xr_gjU1AL^H6%mN`id;Fcxb-X+?WTyi_sdb7BBw?)|diHUJ5HsIHmt8biz`=3Ym(f"
        b"`C~;Cj}TmtW0a{{G8rNh#u=yGIV{|N9KR<RZBI`EO*?Usa8eU;mGPdDA7X%laSqrsBidGTM0$<<tKi_{;yExze0%{NMgn-TPbl|5^LC^"
        b"ZzOm{XfGG_y)sdkvLeHbg_xM)I+v3n@vFVjJ3Cg;#-3*tlH$p*;ap1A8c%Yuc~<0YgYscku`G%{TU^O%khhy^GrwZPzg?7sYR7u%@0W8"
        b"vh;5zUazMeInUznx35*Pb&$4f(A#AmV^B;;2s_@0`E=vbO@4frS{AOZf2gtD5&{#=S|DO{h($45Pr|wywNeA8%1svaG&uv+Mp>oC!wnW"
        b"vz|Fl-zi`)KT3#wzr_ZSOGFxC{Ss8shzTy=#Z9{Nu2lhv@XI1ehHLWFGapMWw-c4%%+EI?>Af1o5oy$)X=ak_Wonc#tr4hB$v8%afz{I"
        b"jz!<*dm@K>}0DxF~8yL;oF8dSEe>JM&(*E{o{hg{R`bBAkpD1)Nz%a!QUHm<hgk520B(Rls6@2gS%@$ygN;@@kw#)>+J8(ts(^Niyg&0"
        b"q58eweB7!^Lm^0#GEI|J0S40e|yT-w7UC3jPZ>@Zaq8e>Ees-lzWx&_>Y&5go%26S0~m2~(&g^*EZ<3py6mN$zbC*nKelVzo=f_7@jXT"
        b"Kj6&whcCSAzxY&;3zY9khKri_m^&YR*k_!nU%Mj%~ix7)j{G=%j4?_rp<x9oC9zA67}?W-jX;n0}elvm(_>mZtS;pN5oF7oFoBU%o3IZ"
        b"SY+fLcB55JnKet-NHeV7CZA0)M;xm%tuF4`{mQ*&W*@q;dY&-uHFob5f)@ggvwaolyamb|W%L(yt!z&iPBViC2xo@mB1?S>yW_VOk92O"
        b")mrn-Z*^~Oi^_xpqd|Y~k=3boewx&d|i9F8fc!&Rw!w*c(h}pUb_!wL~!DL(WFLcTGiJkP}nN?$8&we23?zmKtXt-JLZbR_UfWB~CiQC"
        b"C<l<<1$&dSiyIcEKOPXD^h`4&+wYNOPBQdMl9O+%KCZ}RW48-wq3jq|RLp9}JYm9?lbb?LX$t=qd3&-*D5FpV3c4tKQk@SQY%ZB3iJYo"
        b"ty9qbrIE0eg2nYP1+ERN5HO3`cqcx+IuJux6?PAd!<9SG^t!FZEk6Suw;^wJZMU5GgL$@Ug-m2Z-$B&?>As!L5lVZ4QQqq+CzkNcLM#^"
        b"2>788WY)9&u@Doo>iK*JTJ(nz(C97V1Mh>+|UHFZ+?1Kh8summU^ku8Qt($b2Y$k)6*8UJzS`*2~Uw51R8t$0v%?>avD7&#YP3W${|!+"
        b"mL)Ze4mYNRjaaQTjXIUND<n~#S>-AcuhlZWrKz1PG(4>$-$zI<BxdA5>f#Ezy5q|mGQkP|>%K?#{eOIa=Ga&L|GEA`^1tqS5FVfkaiVF"
        b"#kVf0iA5>4ZxjitIjyK>!O+uHqwv|pWvSz-&dUIz2bauW{=up&dv{ucf^_>=6jPDkuzE0QM->l0ky(caCb+f%OZ|{dwGA_qx;=N$;=jd"
        b"45v7w{lOCE67oV+@N@2US37ZUaE>s2OQ5;&q*Z(oJ}0`MP_K2`9T_GwCbUH7Q4rbuP4M>E=s359A=h6C1sv6Tdw#7s@Pvkfc`#H~Xgd7"
        b"v!PalA`=lospXK!GHWG|-ctgz7^!Ious{w|SeY3q8e^<rE+r7ZRWM-bdV29Z)!1(bFL>JZB$MKIJ|u*C!3V_B8<<qKu8^5~M8C(&)^hk"
        b"!kK;0lG*dvxbFbve&}c?3Cj%de0n1g4kHyvUbo9u?o0bw>~^3-ac5HKeAQ!w9^{Sm5r`og?1meGkz@co$)TJz`geRHW0PxI#BN1Q)y1C"
        b"3o}j%c7;Rf6PNxge%g(rF0-$!2nBTVl@I3E3RI8w+tuG+fTN};h^}X}YY5I_o2YO-0~TmF#*{E!L~Z6qTe=v05_k0d9k^L{n<QQQsXr}"
        b"Nf&$&%KfZ;Y!|H@B&l#KiDO~?LCN&g?T=<w%Q1<yIvGI9t#QApBn}cP}^e@qrkQZN49%UCFRTsaDF1C#G9z_>(EA!@C#~@SioT2<Vc@m"
        b"~7c^W`cO0yFi3UDd2k<@DRQWPr7NKPo>N7Sc+qGx2ow3pq`R|bJQJ~O<nnB;m<r$~zdOGCJNI{rzQ5EgtIm$4q^3@D3C&)bQ$vFShhLp"
        b"|ogMIC@8b9*RDGtFbYvp|d70+m_k6s_ZZHrSfkS6!@}w<Bw$6a7X0lGWWkm4jpA1u|<<8Ksj0`-|+XokFKqeMSnN^Xm?bkhb`^?5T^vb"
        b"QW>JwVtqjsySQ%m)+jg3odio4UfWq_e0an4MN(H8xtY9(w=OU=K_wgJ~=QmzUl0@D`s2gTw4RmiH&ol&AmMjQ(X+A&L-cj*X(#Mc~Etm"
        b"b?AL@?c1r-pNmR@yGvKgANcK>I@~XrmN%ucpQcYT{&KzdF)Oh0Yhk^hLkr>lby)iCb^M>R&2h&!pQ!u4rT+`XoA5V3r=d*P3D)KGe*M!"
        b"TK*myfI8D9HW88|xmcGiynQ>`(-h!^Rs()6Nubs%%Cs!lOTm=J5&N)L;%A`973PMFWQh`BZFaVkNAR-f^r`Ex+Y=2rC=@rH#k69ktgYW"
        b"Y;N+Vu|Ocy4kvuh4^W7~<oEVOwg^r-^3*&sPRv%laUhCg{$63=fPL{1H%CZ}=pZFAHK-tdwP+CDn~<I{j~e7{br@2Hs($muPHzLBvKt!"
        b">d>tLPLOxuuL|NAIXr<Duj&EGz3wB1o5$$!W@8>8Z95-0D?wdhwbhqpZH5o1NKMg-vjo6G>iGl26RSL=u5c5uP?&EAAShcj&t7Mj17dB"
        b"E7f09$ide7A_bvV5<!!E0}{!Vw;hbz6f61k2{2x!n3gPCf^+?jUBs(lHMMH!XV4pi2Le<p4}UNxcN9HmCOnKiu)pajVz#ga>||y6Sa-k"
        b"-y*7dKkr1JguDo(ycv3Cp>Y5FCt!p=%IFd@38HQ_OWc4aYTynDTZ>U4%1F*~`-0BTaW!J|E64#~fj)21y~}N~1uJ_%DU`jP++>4iO}d_"
        b"{tZJS)*$4MplRDGJqL)vjj*T1Jc$(}WM-a1Guc)3aJZrg(Oz*RFKtd8@uU=8dk1mG!TcO$VI)LO<$T>4TTSSM8&BX#r`|RctYx}~DA*g"
        b"H{vX;4X=H(9hy=Sy}-Ksv5zPp-deAtC{lYePi9toaWs$p*zHI(a*KlA8&zk(XUT~#Y5e+|4b<Hvp~SkQjD`Ry--G=A@X+TReBkJno}zj"
        b"^ab|5`LW{%6VO-&6Y1ZviZ)N7hX4U1~8yrIZ;9&<gA0uA0VX<;B(3wMAr2QAxjI&gLE8G5Xk<yBW2ms0EhNK9Du<FPzw3*(04A;^WRBb"
        b"=m1{Oou8!l<@Ww2Di>9Pr%D%VK+JT;riHHXE0ISe!xg0T<|gCh@s=nyK4_9w|pw8A@m{Ba+d(~42dnbSZ8HqmQ7*y&8<lZ7z)#l^($9L"
        b"P2GFD^NU?$Jpso)L**UWF`l3C8ao$)2ffa5#KpF{X$4O|HQe3uJE{*Q>+q^eS6}ni1o-4$vs^iRLxbuI-@O&IA8lL}HHh7>i!)j(j{7&"
        b"SGhrU>`$<4QJtPvYQpGr<LDw!ZtquEV2i^{?*?+ijgs<=1r{AtL1T4n_&E4XC*GM`1W{<)Dyj&4HvA+J&E&Ym6k6xF3;!RcN?J|EqU4P"
        b"@rw|$#zMCbnTPqM0ygez6f{BH%xJ7;ePSwC(39r9<pJ7uD&8k6+T{{&h}{6PGb)H;A1oJ37b4b8R9PS4}UWl(AR42(xz8rF{K7CUPA0F"
        b"B$P$Cp?&HcDUZLZ@6{D5Z1kBNn$huUFxzGYTPONtc6>&t4uir@Jy#t7YDLQbD&kla&N0W@pGwIafuRQ#yc6w~M1D&f7P(mbNjTGm3^yK"
        b"=amZr{_Dei?QW5k30XP-4AAAU-KI;-|mjTldklBW$L;{s*VGQ=6lQ4`@L^pCImlKF7|nUZ>eT<!u3aYemtn4;<Nd~HT38GKNf=fCx2TI"
        b"{waU8_3*Z#2pF2C4o>mg1(UpiHl=EQLQ#+Ex7FF_<l|PPy0)xu4dMf4Esn9(n%11sUd{HBc_(|uFU<8)oUpBumaN3Q9-2uc(;lthlDNC"
        b"an+XAOG4wDq+0{%pF2_em#n|DE$ozAT?qu)aB0N|`%805yi*qxYQY0_JI)M3}v2o=bZ=#o?Qt<7QvwdW>LtvBpr)HY_HO`iRRY>vyd(&"
        b"91OB)<$#jIKOMZ3hMGb)U;?mp0=k*k9{=5uk)DWOSrL)-8ima_F1CEeRz)JbilX-IMly@p6fH;=06Im?%?a}ED5WpCNs=(cTX?w#PwG^"
        b"UvuWJbx%0y9dMQDj@pY|$%bW->F|>15n=_Mux<7rLXO;Y;^FX*<uZ+qWyKJEDJqVy;+gy<=$2@ytEidEo6xSxwI?a|c|~08BA3^l7YuD"
        b"Ia73xEUMN+NxyRWq8<ZxGiK+IXIA-2%ON4Jgk-;)CQgEsF{1zQHWSAs6$=tU%EDnBmvEF6|d8D{V=_Dt$1!L|ILMa@8q>MgSK(w=Qng!"
        b"zAYIxK4k0HPtn`wx1PI?yLr^a5ASqh-^u_mi-#cza44s36~RTdE9-b`L+lRKTs>gpcdE<QhZ}0`Xlr?CP$N)uH4+^o*%g8LkR>Ne>l8N"
        b"ac7sUa(Gof9W$uoDVJ|7!r875IMlwY`c_++$@>q)OMe+9W>7vga)jzL_O>8;H7voI5sTpUN49a-ilcO!d+)x{$y{fgk174Y50I3=79LW"
        b"QrVQGb_wcz>DuH2M#XhnPxDz2_&VJvwyCn2Ld78z4MSp2kpv6-+o{_;g)_Or~{Cq0kK21@WhHZ(2Ko+nK_&YJ1P{m@@ZZJfsT0nTZFsn"
        b"~JNC>^Xp_bzT*bv4U|;_a<_p6g3B2ZsE(MQFRfL?O0MH5%>*_ywx{x7F&+TKVn4XWyURYpuM(Uu7ML^Mbj$wSRi`C3;x&yT6L@pMH_P>"
        b"*VX||2||%KT9h{um9`UyFce+k0Sq>o)P$Y>Ti;Nt9;w=FI^?(Kj!oD{~rT-dz%060li$(!+>5v_V}FeVP4w5Pv{*}qDB8<LNB1Az+XHc"
        b"6{i=P=JOIN%{3`%mZJ4xMz0Y;wLE?@lIG6eC`et1uhO`x<K)bkHmhN|{V9>oU`jA7DONuvGq7>fx=FWdz}PRx_jzWVoWaelrf9RN#jBV"
        b"lK)1P$#$)hN*-5$29N9qvu!>d4Dew9Ul<hy<wdCBuQD?2n+_iA!E&t8yyvw%-$%wYOs+9Ho52?TmZWhmk5?Dx>jJ?WemBUfeHWNp&hA_"
        b"7qYv<~`09RsJ?-=s<>dVjurL}yMSL!ErHVjAITNU#;HdTo}JHS84-EQn6fkrkW`-fSsJo`d0S^aWHpes%}I>j~(k}JFE)A@Tzqv5j?aj"
        b"G*m^Tnbz4s$U;doF}QXJ-a+(^!1#029K(OfmYw5`uJvO`qJTZRyi#YgT2nWie+$(_CHFYtvh)qBS|PbV)tVwNy3POL}rWLIa$la-$a47"
        b"3Q2VS0%5wF*U{E&F)S{7z1f@{x)JB@G_1c`vOh!IfGB0nnFqeFuX`<A6Xiret%G-eSc9aXkDR;;I#`~;)i)X^Jx$aqi&<98<w6ok%|VX"
        b"<FVjkNj;OC(WChu3Z0Crh_RO7ESaQ+7HJ|&+bc|teU@WGO$|OR_j$8Q{Yj4+iTFVCbAe9Q$F{$C`Q&l7Y8p8Z-2Sl)AZWQfypN+%&+6D"
        b"JFV1r?<A*8Tde;8l^da^Z8gRjZT?q5$+AuZvs`Uu-860%(@D*2|+8CgZ1C^6^#xE_$e_9c2uR1O(+N<OrLcjh-@6T<{Tl@NY;`j1u)7F"
        b"LX#QuKypYoA8zsSN(fBSpiI;|`vx!`;pwfXIxY!*hCf#UC1y_JC-n4&|fgqVIBc(PJZEy`C=TMB@cK0at7Po8F^H1jG_mwOGe-0?zXik"
        b"@3eZi;tGbC!D2<4g`+a?My#ti3FoBWZjYL(=*aT-|MpFP{2r8Rpv2C*ES!vqyn&V*8KoP-dN_ME&^r4@toAJm~?yL;lX+p*%#y9>ye5z"
        b"fVaLJd8<#(CUi1g%3lLV4!&AN^w0MoFM|xJqfCm$=tXKC^5!VV$QT+8jN#^Vn%O^`dM=9RL;8f>HVUY4<`8@c^XlC>~sHyrjOZd`%WC3"
        b"&JJw-$lD$$a|3ENmg82jG&ruurB&|mn0Sm=x9i*nF8C{xQw)M{Z)^He?>L`WR=gGL574jt<ExuzGw<w%H~mXr<-)=1gR%F4QyL^X`+BY"
        b"Ko6!dSvIv%me!KZ_*xFWgGI|&MsW<W&Nv(!euABa3ZTYpPeL;HrQ4Fd*`peG+0Gc>Lnp+>{3%b{ac&ILwn!Ac<>{KEf><$jlL4cRm+h#"
        b"Q-Aw`&NZLh;SVP(PMtQqZIrrg5XuWgG2vWsv~*KS7Abh%mPKTTxT6zYVn2QPQd(xceHoRb9ibJLVhI#1rND5z$Lo~2!#A0I+q=;N=GF`"
        b"EOIz<)?I%y6w1Ibl|1;|1V;Gh<bTv?J88Am6vMZR(_Vpw@<@j*w=zYs-5qXgF##(wc_n!p^<*Zi)6}^RU@db|E}3Uok}XsUxoG)1Hb_b"
        b"Um>}ce!y8J#$}!MA^$%IeN-e?<hDII!_W;<}Hy^06AS@XE*?vQ@OciV@g+C+p6gKnU#g1?YJculc(y)+c#7Tmc2YNwR`D#w{h~CqWKmc"
        b"=>NLZi|d;<bFTK@j}Ll(x;y^TBqq0Le_sqW{|P)cgKxb40NpqJ%<b|0`PFC0QQ2>#3Q@VPVIlbUzm0yJy@CA#B9tC<|M&e9#HCu&f9sz"
        b"hBkKOqKarZpji;cCK`ZqcJ-h@Mc;cadBBmshDsA9Dv`;{v$xyKm?Gst0IqUaFTtIuSk(XopID?Oo+Nre{%}-vMf3yg*6>Pfo2OX|#Kr("
        b"Avb*r0L9$*5Go8)q^gz+ghPpQJJj!gqBHQ#1mS?e8DST!?_9;P4|T3#Qq$h-TT0d1HuE8N}dUuq$m{VrLgYgo6lPj5zwPEH3FeI`<MbQ"
        b"|oJ9&|S8kB81^gW@XG<rQSXTWs9gtT`lmBuD2(jUBayl1eJ#;(7xLpkV8Ba3Y$ASR?W00dCt+yMVl^Tu_)e!yQPWiee@#&ej{{uFerPT"
        b"V!dVx@VT~1}9Wj5zus5#f{~o9u^HW9dryX>;1Sqn^v0djTCG&b%!d)nDnV=q1`vIqDv2BTQelhRhxA^nMI88$*hEa2qv*MX#%+aT65v3"
        b"HeeOe&YM$KJJvdeYE)>x)4twXu-REPT&s?{<_iVHt+f2EI@`!;(TQ8Luq{lljF8UiyHktfM>Fy~cdvG=+T+D@Q34qhhP-Yl>B)>si5c5"
        b"X^j>_t{gkV-yg6Ee&OQT+DWzHL#?KXmq)=?{)4j{&`$NYgt^s^5X;rBZm^f(iyvl5p6NDo!_5x+pVo<xCc$p}G>RDus4O6WiN3TAp@gt"
        b"?Uh<IpeyoKrQ3)$>6U$-u*4bOrlSj6T=_3}hlKcj{YnQ5-Yz&lq4Chye>M!{gM$gOl>nJu%}XhG%Dgqb4^gzVHk)i~DVUzF^Ix%>T&GY"
        b"W2OQtj*8F)kdOZbYWec}_g|1~N+S-S%n*P7E!F(--sCQE_$EEq{<u=^A<6LjrAij+?dmtJayzqgNH8yG=ASzu=8vHP7AMMyzQXehVmum"
        b"+bUKdHV=$$i{FiEJx=NZPX5HwQMx90!OzVKV-%%VP=7J?1%+}RL)`Y$+e-v+b;9rNt$Gw4F*Ahn>^GjY*Ae*DR_`>>i(>}u4vha=j0Af"
        b"+<i*<f-J7j*pDLyaH^|>9;dPV_nhXBUy}#8G2+QT&&GalQlb98M6YRSka2p^_v|&go01BO2Tw4_#eamaMcBBWiWnxTWiqowoY;^o{73w"
        b"{7gw%&L{w(69^%&<f`|O|lWg^46M+1&Z=eis{$agonlE7+H42xde^x@H%IH$7oMBnADZ(K$bJ-pV0%J#qtQFIEbkuQhtPDtQdap6;iB0"
        b"3l2Ib1xce}r+^1p9>H`#(EpK|)Q#IN37x(pxoz##S4O5c~Mv%3KjZoBFuR|I+E{(SLGzgw;OrEt(Y{c~%P5YMa86~F#;{?iViVzIF<rJ"
        b"9N1I05%IL$fl)b!;hiJm-^i?eeDmY<G}%A)oNR!O;eEOVLvs{&Mg2_*+>k-`D?z3R%>jM5gZu)~k2>pU1xTNvj0@N^teBGnC_3;ROTe)"
        b"9U+c%Qxu3FTKA>YDQb~1Hyv5+1sOvKYt9hkzvLUKLbPP_4eU;V#mlrHL0z0v}Un@T*c*e)wYfmF6F0D_?2~t?xOK@hzy>(oEI;k))#|%"
        b"GUOBY*IUY*Hg2UvnA@PqjG-xd6DxF+&!8xKY^ftTtL14U#+KyF0YrU|p40Vf<x{S~$H5oKC!v?kKL)a`N^IC5{$bS(%u~q}noP1FmD8;"
        b"j^WuiW#t4T-f~KWWdjt?4F%J&{#%0o2)N!ory%Alri2GN5^yc`9bH&his{*gTe|O2=g9zu|`cAiAxhDECAN0fO)|%S2uNT#vFK>2HXM*"
        b"jzyU*Ss_s4<Bsy59xtgf)9zOtxbm3xl-<^PYO0KxvDC^EqRK~cm&iGL`HKLkbcvwJ~deY)<u7Zi_@2K|lR2SE||cR}%FZ8|&n<2G++pv"
        b"<!+oyE`KVAyGB8yzz^)k>>sUm2i61l5z3{QLqiWw{^3lTYL+WHl|R734H--%_r$(4Zer(Uo(WYe_lrlDPEV#bk%pelMkrW!X0NMicR+C"
        b"ZR6oY0tt7z?WfldPkoWn>-!QeymS?6jJ&#gRT<u^T*+&AAq&#nbp4j*{OBHgFQh`67kIqgFR)Xs0kjarJi4oD}i=D40I+}2*BLpx|~cH"
        b"w(DgQ2dx+b<rZZKA(YzWL^y!yWIul~Z_tnCRi?`eQ(6;5${K3yGlY@VvGT<J*dbeR=BHMrjl>tkx!P1Q;%c4g=@9KvJ210K;Lon{1nU|"
        b"#k}K3giB1Pf1=ERK98x4~Z-dV%^?0|qJxXTd4nq4j1lrRvU1!(?HV*5tl)WJ9eCo_P<n7!t&L1_Dmq`W{7Zn)l?quL}`^LvS?kY81TLy"
        b"+3FLM@hrJ(FvdFu)-Z|7vf-;~vT)z2samKN#DGTH(|DyLc$%$4~OtHeA?0c^uT78(;8Gi?OA>_f^hd7s^RFgK3vHu}YmNY5TZb=cTJy5"
        b"L+kOrU&*-d$YOc_cbl!`rW#h!ypB+}GZnzDa#Ka`X7ig>SwVwt+PHu)0@o*7M3LdE1`%{inLA4<{|aEMW%Eg5#LeFgcrn?UX?kQypfy6"
        b"k};H4RYEifqI{WW?X6Xw+(o$C3O>}8(YN&CDpUsx*e$P-^{cXjhAI{^<wuSB|{ahfh_G59`$A4U%H99Ro7UOU4-OC%E@O5`|9e&f|ua5"
        b")8pOVoM-22q37{@)My1jMDt1Wf}sT=dALKhI3nt#sM~97qf1@lY7Mp4ZfzUuE-YBqhU+#$jw)JFq-VUoRhOO?JaDcciY57nQF>*@QE$W"
        b"k+(d~BuD{%jPsJo;LZpGKykkaUV_)e7=z1~><=)yez)oIclb*%Nz%eOrZr1&|&zW~`|3mfC`{E^R=v0TyK;OVL4C>n_jrDFZO}El0ZyP"
        b"A_xbAB=6^pdgh;zBMwm+H~F7n=&t`RyY8RosvedUFH+54Nj>4{0|F}p(GD-V(rb}Yx=%U(@Ga(Z))o*g`oKiL9C{S`4U&a7+6@&~rf`s"
        b"y5ysNkRpFg^g6lZ@=yc|1ZXm@ye-WGAbAVQ5-q#tB_ey`w`)@iQ&zDfjT=V5eQA3t)YcwgzgLVfAQ&lOtWWfhDh2909d9VnQ1Qv}k=Ly"
        b">OztXtb$+8M0DbRaa8c+%uk0J(daXE3M4}$O|OVypTxIiO~Y>$hzJ&Jg4DrIM;^U5d%u?=;nnbh}Ed4YoBVgBUK^pUK4z?lO{bNcuyB?"
        b"jX|Ypcb0QfNk0U2Y{5p)@Uo?bfX}*f2^?3L*)#ch7h?sCqxSQ9+%j}KSANw~?!Ru%NwrLmr!dnBdsl!tIO1N*p^<AmBD8IlJIe<KTR8+"
        b"$tzt%Lf(Qm`*mZKekvv^yR)JmB{qsT@tJHvVPUR0#7A)>ObyZ71TB7e`iX7P7VgI6MGSwPPqqbLSigl8dW_yH@)9Vvsl1IWz9qAKs-cX"
        b"SZ6i>^JHpOaRZuV@vcmRssU$`RO$O73jMA3JQE{eU?ZF^&#RKt?52C=bURj}K7-8EiI^Di3@3gMFco64&+cXu6RVyEb1fPT1Qx=qiMro"
        b"uja0>xj}_n?a>GmgN)SKEwVF+}s{2h!><GQs<X5*PHhir%@*n2V{zJI(QW%a<+Y->|^g=;Fu%se7JC9_|td*U|i@&LN7bQN6|!%_%z?5"
        b"Fo3Cs;S_v0w{5PySW^m=e2n_`3jnru#{^;)|ItwxM4Y|DLy$nJZ?9J(w6Z(beAr<w01VTwIC>ogTC}fV&f+qTfHlr=`Zw*Lg~{dl`+kj"
        b"1ZGAwunml@U`ClN?D9C9fm6sQmH>{-f;ZE<Cl{4HR<23v_Yp>DQ@u7-fH!Ph@JhC~R-38zV4r$=XUJpVw`|UD936J8Ra5Ry<*ue5?2gV"
        b"L^v8mO&Kk7%?0mgA+*IV;D<Nx7N+FQ}*M6-~H+uo^IGqzUmSq#Ofa%ql`wM?<YM>F>)Vn@8*xXQtD(xZgh!ZXRa%c&@{{Fh}CJ8FQ+?;"
        b"V(F)p+2WfGbLbb)e(5OQ(`Tv>!2OJvu+cs{Q%<#kpXQ(8r;bV@=jq7d_pHEOPryPiB=$ahzzcC^KL4C;7sT8yP&=qZ)?Xhk*>ss8UhMC"
        b"(x7zk7&wA@Uy{qW0cHbliIgsK`?Hhlv=Jl?61NR&jmlgNZ1=HxUC5CL;IVMC5rPk^GH@u298y7g1pM^?!E};EXg$BWSaxJG1b+jp%E^B"
        b">oR#KgvI1KPupl*pJ05S}s!4S`jAeAF&@_rAF-cu4K?{a7b!H;E&YLw${F}1)AHzBr<}Y|CajMjR8M|ejK{vkmTqDyIJuZwa0|=Vo#qY"
        b"ueCe|rV00pzdAcLfNW~)T^nrXOrpvfO4ob1Ezt6blDX`xdO45S4X(h$auk`x=$GS3bvQnV1VD0)UGU@#cA}|h{>AgLT5M&WK-rqYB74o"
        b"99z<+<Lg6!?Y~hJJfAn!pRVqfsY!k*=wkX>}9h-is;i)S=Z85qN1I*%)1P*MKi-IfJytQ@}0+{Qt@zv|rdixNo6Rl_nY6K2qU7%|?WO?"
        b"8LXm=}|a$%U%z2k2h*~>A57D}_3-&+B5W&6!N<n7Ai(JbF-Ua}h(U3_WM&oB;3#Fr^&(iX}C4&dr&Yb-PN0_%N|3Z+jk0pk;klS}=iW%"
        b"AU3pp{5j;R^?++aRhMB~?_7fwrq>YO8n_bD@}4q`?*d9k4p<Z1D!ytxczUOlh`GTzv+-M3L`BX6ht%MuIC?$qB_bboom0#?(YaR#=Y81"
        b"1GHqo;jnNF>Fwr;dzQIcg-Jp?AT)IpFX<x7Lr91wOu-5UK*lxjMA4a)v`83V62l-vtq517qkYyQ=^%f!UJ1=sB&JB207e+cqnIK(_xgb"
        b"{T7{flX?UKzC)v5ZA_9gaO~@Z$fx6n|MDE4<L)ZNB@IerW^W9sC2{J@M^5qyJ~sN>vz*sgD8pbWK$?T2L}WA(A*Kj*^F!+!dTP7YwICS"
        b"oFi6}q=b9$6I8w*&G<u}<QMx0%s@`8hc8z*X4ZN~V*+Ga=Zr_8=5>%(l-M+>x^Vp%hf|~~o?w&DiC;2nVHoSkk$#QhL(gR9UoR4$T3kG"
        b")rtmCUz>vYBi4yXlI*Epzku4;~_Rt^yzX#22+k8qMYJAg=deni{u>aq!<HRRgr(SwCUMR&-p+Z5KdS&s@S1!Fx$7yFBzs>`i<y*zj<Ds"
        b"Hu0rBl;-3F8g<+vnblrB{0=aQ2;{r1DyZ42UydL(B=Z_*8u2*)5Ef_ip#Cbk_gxC_Pcf@@O@^O^g`pR6oG<Hd+}A8u&xt$AX#9ucSz{X"
        b"-tUq;n^03PRHKsZI4cBi+8iY_2lB74DaL|^!|Fs>ErAbvaQXM244&*vzL9p-rLb+)V<{!#5)ZBr{$$tjq>B8q(0(~@KH18`7|JvQK(~!"
        b"RvTF&Ul^rXHtdloX<jixH;2WWJ&u!8A{rR(4w;TcjIA^0-Rt$a<{@QQ@W{B-^y*x={f6oK{AFz!)rmL^RH_<p4Hs`e33fnV$5|`xUsr!"
        b"a9(4E{Zs7TP^~b!5cbDG^CiuO(zx*i|<6-v^_OJi?7Y=lAc7`ypil2t`v%wtP)EcX=MJDGWvCOJT={l;}(5ui_GI$ut1WZ>n*F*#v9X)"
        b"oSn7&cCqUFQKZRm>Z#w@3)z(?v9dubZwa;8;)81uB2r{vE!xT^ih=8RAmIjDLmjEh}(L3sj9PW1OpH4QXQ_cmh&%Ssz&ur1}#Y<gBt$!"
        b"tBYf<Xi4z%pMZ6?cn8cqFq9lnY7TNX&Qv*F4u2b&cy-guKcW)QY6GH8$ayKHd2Q@p#Nt*qNWY%&v-)x*e-?hPJ0Q)R_23X+L^~BBMV<3"
        b"p$q6GLF$s*<3@1tARB`*ccM7o6aL=qM$&Jii$7Hryq$Q0&_aV<>sdi%X|LGpMOV_{6oB}&s$pfUnCvYcYiwm*ZF@LZYTRzxt(9G|GNEe"
        b"8maBKw{8DiLpZv(rT^Ri+C@Qr<^1i&+dBI{)$UaN`oI4d`x}`W|GylL7Qza;XDT6o|F-yl{vUP!^DSFO-JnTKbg@}#Tn;c+{Fb21u+PN"
        b"!CiX(s$piWBr5?+g3VSaOZC8Ve^EW#<-8B0s0)2gL_q4qQ?%K~NpJqhI+j#8_EXrA`e)qA)(c!NBtgL(Wfh_!XIt$kjxSd;tU+arp?{B"
        b"{p3r;rG=^0K0vTL<L1*{7NM3K>e5}QbK!GIoN-Uy-n<e{TOc!wpdlN=w+54Tf%uR3od){`3TjkN7<q<VjW-?c{l?5+J2J*{fBz5Xb>9_"
        b"4j^DJ)pkEbi4ID`~%-<!`<z`qg8HeC-+gAg|~C=@-~l8euklDNkLzd;S)*^^KnTw+zSc4_OB>d0|vUn%9qP2#Gy9w0qdlEzqt@T=#q0("
        b"-k#psQf19T0}}ib#5ZOl?RP#2hS7+t?tuh$d0A0!v;HC<;xG{omFu63e1GuQ^xX<Z97;$D?e{nmZ$FeVVsn!w49T13%;<InS8l&d{I`n"
        b"qlmk1%bo$2S6ECXu*6_v6e_yi!C4%~%56?HEfO8$F5s-LuxztWGkSDPo#6G(hb&v}L%j4vJ2}#FebYnX_csR*(B|z^&(*DjFr^#re*12"
        b"qlH4Q+?1RrtJC_j9t2yt+o9Xw1t6fzE`uw3r(x=wXc@=y9i)x|q_4)3-ksm^@&#fW2ovSDgyo0FV5!ek#c{{A$2(TLQve|M&1;4EhYH~"
        b"8mq&TI1Cf|`)+gd6Zl(-l=Gs%z5wX0I6Ytnorkd%cDZ4P;aJ|MKY0~kv<*&8>dF0PIbWiNtb(<!4}FN2=`h{*aP`c$(NlkkL^Atu65@b"
        b"x*w+P%CP;*wVH^^Kx^n1k#Pkd=f5queyo$$t2kbaoNnU~tM@UFuPhh1E!f-b)<Ey_l(#1~k@ganl&cLt|DA2B+KX%RXHgTT~p8lr;BLk"
        b"26ZAGBH`eDx9;%ZAU2)y!E*uRY$dBxQ(ywL=&Ag1y#|m5xb^VFz+H2Znj1qB8;P2_i<&>f^f@5PCq%S?@5IekLAUOJ-Y3T#T(Hn2(Ttl"
        b"t{ZMkdJi*G;>LHpFfj5=pBocOTzdCPtRPf8D{Zu7^}W4%Pu*poC;4Il$~+YzkuK1N$TGUww74-$l3N%7qkl=<F=Fjhpo2uFZ_lthw=5d"
        b"%vW0+s?>cMe9HnnKTL}xh?PCXUW#h%R=ajvMe5Jds0Kp=M7)Q^gplMunx7B`9>E_%N%&tQ7wT18A9!0O5MQzyT-q(C})x`UH?(wF4bfI"
        b"@-z6aesyx!6^H`KhwuIfZJts*K}oN8%)BSBWsfdnz(c@lkE1HOWxOKqRc-GIppQ?%vudYnBzN8C1JNVml$Yq(HrtfGh}D$B;Iy>%~R90"
        b"}9JR*UE93u6Xv(ES7`_646ka*`4QKbrWN%98J)bu=7Cnx8{J$wa{dYG_c%r>v_Mk;5Y1fLcjiv$QVFY9L}@gljd^`rB4L;N_Vbt-@y7;"
        b"8c&cd)@RtLQ8FEW!he>Ggiq<d@c#QBODy7V>IJ?ODi`q4!_=zGv$;;qybh@Zhhw#Gg>y@gah@Y<rQML(<cEWn}Fi1!XGwxyZnBq^Ewo5"
        b"HOAr2d15sms5Kc1yG9D?{G<h+QeZCfRt382N7K`Gi&d6I@?O4hCz#Q?-_TR(DH)4TIJc%|szXbZvkTEd9&9_Y5mMTFnKce_-`yMam}P3"
        b"ptJ&9K+bQ($xh5BUwIzO2@d21vnq2NDuS`(}AVLgva9Y$_16I?pVrX0S%>Aaj|5{mb?FCwxs&3X+R3%~P_#NK*^fU|J4lmAEB7GTBeI?"
        b"V;&{^W)#S_8_{#1lHGY<ts46;NgE6`X9>dGR8+^cah(P!MPp_C+3?)diHbHyUDBDm>#3M?)$>5K&$OS!B7<Wv>gX?KjwuMEp<E;VH{x;"
        b"4r{4`HlhZfRs&b9!<{?&c!qy0GJx@Q&wLa<0AWdG(saYl3&8Lgu60i3=~TcjLCP`Hk+=N8;xeeg~`~c-U~cXF`G|Z~ET)D#iFJ@P{w@^"
        b"7Ws8`AJZn*ACE^$7GC^aXAxXo{%b77HqG7($oi7CF}ssw=>mmw9%A7PRs5F6~FBrIGMJGmcS~*9=Gb0QY~KGIwlN;Jr2ms{+0TyMn77}"
        b"E4n5ZEc6@|Z$=J8m(JDmR;c@xrgrvbBwbg+@6Jdg-Q~|WA6`^Og_*Z)bq^139JLC^WvytGJeQM+U!Ksq9RPo8lQBscU-H<ub<r_J-_+@"
        b"efZo5l<6Vr{M$eA*^66K%-~l167qS~ZU-KPVM;7jG46>e?!S^4kszo)e)V+(A!;t^=wWW4_xU$>$asHhYS}@zzTqyqfrHFD_w-0&~H~<"
        b"LKtN5wDnaSS%M%)0Wsi$FLwiMgUE*q@xmX(ZWA<J2q7HM{!ytr!(nmMLV%3)SWR@PDAqS}|bjLt;Zs3X^&yuo-5DkN&tYnJCAFA_Sqwr"
        b"B8>KrkgwtVxS4p!+N1A6JvCOT3uY5W4+|Pw@ybyrUNFS`0K`k;b4eG39`Q%2JLvZ1!c@C`ILDZ$_<=1?kF|i>%)2=7djA<}JtL5=_tV1"
        b"CO2*LLYJOUYT#3hbDSAuscnj^A_#v!{8k8hW82a(e$CRuWGVu7jyykir?TWbf2pat^;t?`*r@$oyNkSF8d4izCqqj75N&0HQ$_8!(BZ@"
        b"alC#WUyabIJnRGH5#bIVXmu<1S+8bcul2`6_-~M4n`;latz>?M&b$HtWH`b76;!qBylD?9zT`3f(lYq7;O*b0E2>Y8JJ<h`@A!<(?U4U"
        b"D+$<~~p#PHc&wnp?H<eR!^{?BX>}S85QZdQ@b-h#eU&{Vq5z`kQ06f*B^A7;MPB^V#jEb(T#X#~4yBKLO$~bc_4^&i_3Qos%$CII~32|"
        b";paYY8Iej_fS1=kZp8Wgc7lXEg9C9&m+YE{Dnj#$%+Ckh`8yv*jjFiWSDSxKd3Po8TVElod~X5Ekb2v$M=I`Hr)^FTsIRCmmeK9GN?1)"
        b"UW1*iz;FFW17B)5u+OpuBN#YSBu19gPHy?-u4(q|i|rEyZyYn1p)bV2q$ACz(+m3uGb_OPZgGu#?Xk*7*aEUS_{g^eUNUPsCYCO@`SYO"
        b"P}MWRK~}Ry#6)0L*MrU%e3KC&#-%X`<ll3o5w2`TdD>omOu-I1(a$sc#>4KJV;GT7YJ)a#gLULT7CvJUaU$@P?yy5Gcm1n&GbehEH8!_"
        b"r?r%3)hVsd7%A8!Nt<nkr+W^6`Y6{P>oGs}GNm|uvTxS$<C7o!IWNL5Bf#4141awUIW6E3)dbX(P^01wknH%uIqjrU<gju2gJdYK53O@"
        b"rfsi;b0cP*OC|F3Z%M#Z6=M}r#8!h83_z|@g6LI(W%zK8dnr8XJvE-0BR^5i6os~vC`?V|H?oE@i>Eu9GR+TGVJU?ZO=C#vH>W1=xHU6"
        b"qV!y{<bT%=Qocg^Zlj&)8%L`2|bqHeoV4-c~sNMh9H^dYv>1AF+w8ai0y^SPs~sSW5w5M%W=?A5m`&Wy}D%FQwQvUEEzxI1(^DQUB;l$"
        b"`qH#kFN!*Cs|0^{(;cYJTTc*08j7AanV(zr4F<A_EX2*Yzk7QD6|0yt+9)+_>Q*dv>&Fgvr0glk9eGQ{1a(nxXlCxnr+O%01sAoKk09j"
        b"Sa7cgX;ZmOZ~#djI8PIWRruxt)rDY56a$$DlU6Qtg7bM(~I)sQW)sNO%%s|N6$HQT!pjW*gog>wkStGPE{(P*GIq%ei{eGP7SuwF$0qj"
        b"T2<Q$wI3{~o~Y#KQ(6j^`#?O|c%D>V(@d^NP2(>0=1O$h!m$)hIj4z~vk@QHvzVT2Q(H%i^s!}@Y__<O_)?V+^R#>6MXe{pY<JI&JSjH"
        b"7T<y<(Ong)qP<Z{B4tR;NqaFx84?Xr#N5{q&dM0`oi7iWgVA5psI=_ln2_Y}{a|P8?K%ufoQ9x-Gt_;*ntBN_MbYq%1Lqu(>m173gCHX"
        b"U!OjiQi885Cgw9_=DsqRE5)|w^DoAo3Gp7|ZDnBem`eTp>l*cY}x;DG<20WXo88U^2Jz{0Z9E)BoGrD3w1DpId#v$Mb@0~O9Gu`0(w(_"
        b"!jgx*(v;B>P})@$`m15>BSOA8^2-y1Zy2^m#^#%^>m2>=(rzFgC05mAJOly(fpT+F;zXgvUm2I&W6GWqo>fPGlAy4L?wpzf(X)5mhw>o"
        b"vmZ@4-^piLRuGOyeMxmHN6f5i|+=nWuz2OEag7TZJS$%#`LsgCMU+0Eayx<drE9Tl@C5*^sXjlHNSZI{7GpxX=Up1kBxjJvy3qCL!W@&"
        b"B$bg_m}&VePl)fQDYz1yo{gi-P(@e{K$zumSCM?UR)Z2CbZhNCn0H7&C-ir$w|Srk)%%9wKxZpjv{!XlLv-I3R0g|@BRAJawc>e5{_d+"
        b"nk~;5msM~d%R%aRoefoG;w6So-N&Ny&-yy3`!YTDVuXF!YY#xjM>iq53iVqo*MfPPJ{`Z6y%4x%!?UI@QF9ymY`u~f8LX7<%Fi==evXK"
        b"uE6!sqw6ig#oByRda%@Ou(s2(UN5{+_NK*0i9u1>1Zn}BILb_U0gK$){rJj~cGW5Ed~WJlYEw?=MYn-SIb?!{NT<xyB#IfeeNf}y&#x$"
        b"P=_krmhs9C5pM-1TYc!}-PQ=;KPAEhDJhJ&ZP7^zcqf;zv>wT#(E>;{0Vuyk}25RcS#7jpwDkk*q8JP26Zq$}>z74S3K|v_+)?V9BX=h"
        b"jVN}HOiLRDA7&V*1URT*(!~2$lE8UXFcwfVYJ559hMxQ?{Ht;kzQjwLrq<wIj#9<{C1=9V)xC*PedN}v$t~s5j^ZQHB{W7bm9+vmv77W"
        b"n!l|7^fMnf>FYQE{Zb!*U*{TI`g6+OBLV8d&;x60_&aNBge-etZHbphJI$ndd6$pr(WAFSD`S>!zk;~!W^K;tnvO8SK#z4Cu>&+8M_ub"
        b"E_M!HoDp-l#h1&$ZClf8o$ibzv8p&BZ*Ay1)g^EsZ>@Zw0|EdGrr>dFU51-vS8o9Hp`6cPsYG4Z6KaFD#;5mac01M0|D4~j3h?S?RS!K"
        b"d3tu~~*Hc+kR+t=FsCGg@pbC7{5m1%Yyf>8T<efG8wk+WN7qR(NR+T5`4Semuh&_OJJxixg;O+Lw6F}i5z$fRyRDMfT~DrwBDAa%aT@7"
        b"p}Q9FAR1^_){D0JMlmnlr46g~MxlfzgK=+R*X4ysLi1F4EMg_3$J+goeEUyyJY<Om=JPx4CEdedz_I9TqI9yPI)sm8vbLoZ|UcIO^p=+"
        b"v{3c88no+=`70naH5*NwXzp7uHL_)Vasa{N3vTBqaTkQ^1<*;W1=!Cz5C15J77Z2SYcxNCKa}+egMlFZ?yMr4ooW@O*r;ew6vjT@Vt4("
        b"soE~XbI$57O0ps?P*?fvj=K9@@!Ly6HutnH^L-My0%qNHhjWlunvAZWe=7R$Qubz*mv{n#)c%qSw>;mwrhAe<q7u@zW6Pm$fBEaL(#{u"
        b"!Yp?mwDuK0izF<|u(-MSg6xZp};gKShgA;KhqIw*0);<JRhQ*}K1GeX|v&%4pg@tVU0J&r9Xk+fYk>$N;sD}oP(|cA-`<a4rynTtTla$"
        b"^tZ+*ihyMeO7Q%jp^s(9tPR(^6t-FY=H9l0xFWcgobc9*xB2Wql20My#Ods^oqxJ3RCTCEavkTk>dj!uqUsMM03BVF|i;f9b+Cvs6D-J"
        b"?Kb+2Vd_P`~Fc7e}qso~DDb?1~)4lIP5@xf?irAma8~Xj!21al%VBGS9n}ylgy@mt60hNG|*-S4l0Eb@aX)yg5I!{RNCQF`EkDr)Su>s"
        b"lI;JWG|N4*wiyH(ZIlzmdRz!4}+TNgVL;(?DD$et`>dfn1q(J49(HKte7pT&FBOtj#@XU+T`cR+@->FSj`Iyh>+01c?KB~yEQI~xgZUd"
        b"^0+!ab}?@i&UHR%kEsj=haah1MWz6G&XF3I|8$K9U?%VP{=hU7*VM-voM~>vv&(v+Ev2*N4IDzY3@nFLWc8FFbGY@2)t3+uJU1zGqFaw"
        b"DPUZo1m20gp@(hTSM8<f=^SKpUY?r-A$*(fzx23MvK5-1i(Gz^n#?t+dy=dvv<<3B%$|R_9{<uw~?TiMuBppk;F~GffTUwk)3@;DSm~i"
        b"w+Yg_w@oXV0xU>&1XmDO_?1x3mR1E5Z5%~*b30SYT2SF~`HwOzS|gX5;ulr%FEw^5$cOsZ2Ei@KA!1D15pL|m+UHr|Ub%N84o>ziI?sC"
        b"$T3SN{uMB*8Zsop}<Dc}mzU$!aLg)B|(tYX~%v&l?hu<~74=p_a@YaV|JiI#HL4G8$Rz4%_u^u`=339qTz*3N`LGdknVCjYAqxURKdN-"
        b"g3U@UET^B&yGNnRck2+m3=|a=>s<?CUUoZmB*%=-Ide8WtNn1oriqMF0sIGlNp`$kp8L^`Q%Cd4lu=55b(X6RbXa%(y}(&r|jo8^jIg5"
        b"1A+C%CY7z8SJE9EL^b2aONsWfBXy{_j-To8I)=8)l^;5?Na5@;&0SH(!3nljkO+oVyzWHjyoxw)UnY@H)3t@8n6C+M_G=&@VJ`ex^0)b"
        b"pFHzRnXV=>o&nY))y7&UXML=?tyQ^+4O2tMv)gIp7+}hCfPP<pL&%Z$r!yW4#SD)H^+Xvd)YQf0o`Oc3-d(Gvas#*{IuXJCw3WTFwzdx"
        b"|>e>=J(<p&DC+AjW+9`fgIV6$#al$Q6Oixyx1di)La{-1)dzoe#<&;QM8_%8}@eNXXtN;F>l6BC6*z-QZFt%UZODtt8rS~-o&FX#Y+Y6"
        b"j_f*r~KsT46;??m%q{hDV)@Pme3l;Wif~clO6pR_Zo56A6;+n6iwQPn*PZFN%k{`p8e%%PM6(AR1RcOZ@Rsree6e#AGxy*n6HoPWmAWS"
        b"YBe#R~BVbCJiHBkeG}t>L}K%7&FXocs*<i&N4pY>(;x0%_v&j!x<*~trK|HRz%mUJlGe_4RM=Efo)s3%Q<=2N7&P<T24=ds44_+r!!c6"
        b"6e8LkyJtoHnyKT}CN;SDLU3M#EaAgD)*DOLvIZd8mD3M)jsBgb$!NRRSJf-?%m<n#Z46!@!%)$z+R83@VLoL1-m{sdSW_Ll=-#*~y3<p"
        b"^63fKBbMxW+#r3%vDHR+5)w5wuh-=xKGzLg9gZm|!$vF-9#Mtr!Zm$@rv^{&;ylV(fT@wc$d9w~nU+yGjzqkU1(Cx$X9V68X#D^|bQo&"
        b"*suePg|TsX$hPg|;dz<g1Zg7k3+JQYyo#V;4vgED%kLYqB74VwU4|Iw}L$Xsbi?5z;dG@<op(8*xfiHc2bu{_NxO=`?}6u~_2D__&@iy"
        b"sfVxKs4K7f+A}ftLz%^vC9GU>Z9(gM%_4co=iGRmvj3+iK`CWUa)=ZkMkjO6yQ2Lzzdx>8M{b4{el`XV1C4`W%33Y3PhrWUc##b6-Z#o"
        b"33K3GP%*u1L?Yw_Vb8aBbg~L!h7=vVp~AvEUMgY;>YH9KTp*jCZ3Qmqj9v1-O%arlL65JpybRFoGLDIRqX<JYg;G>+^yN>ug{%rBJOQW"
        b"$GKfVM4t}5j<$F1dM|Wugtep^+wk3d*U9I->Puf;<gNZop@=-v-B$Ff;FDExwXk1*{LcRi`)ie<IQ%O<UHnnrns!UM{`q}R#zBK+l=bZ"
        b">e+Kq@pk(p4P^A%&pebatbZ&!0wV1@RAQ43~21Ft2(ER#=d;v*E82n-3{-JH{O0n4KgU{;s7)Oy|!DYv_ef8}UFyh^<hv_b6+K;0*O#U"
        b"0kyY8+!!t&^6<&NjPL0bZCD}CK_a$CIle!8}i$NE&}{L)l}AKP9zD|f4U?|ym(aMT)=`+Hyd_O92-W$S<o9&2yw@*I!zIrvPyg76l5b+"
        b"*6x?#+zfJ}qFZV!j&W*Y8hX&rW^&au5yJU_$yDbOrh0ZnEvC-)=si7-g-0`t>jZA8dyNts>gTpF5T(Zr6VYqyA!&4jfhg710vvtN~HQb"
        b"7o>iEx=e&$d{QIz%}6<$12^Eti8V7UWaE&h1>5RWAEJdG}><(ywe8*+iLu)>!x~6_t(-dwvwyELEp?>bDf6pdFxwQF}LflvaC;kIfA}!"
        b"v1a;bi!OgE*RKA#_HWr4n{=M^U*G%=KJJA5oK*4gUzP&M#Pq-CSS|{6YybRj01Hss6%JLzCXYJVVYT&$!`wWU;arT+As4H$;IF4owr=Q"
        b"BjC<yQ7rY`2zSWvfZ>ON|wrMM~63G6gXOjOWunK$C`u@|I&h&YQI<VY!G4Xm2x#9ij7r^g6^q;SN`D)a+*X(|yERBPG;yzR@LfFw_SSM"
        b"GE0pj@)l5t_QXM-#nqnISUi+)2>x76H69S<}Mmwb(T`Z9|w*iUPj=-MwWU*7c!E*h+%Y`N|LJV39Qyv*7;FImaqdtQfahxG~w@#-aLP|"
        b"L`jdXtoSwtbge9KjsfuRpqZ>y<!j-P=6qixj2?J^d;1^i{_5<1N6qK8Ml@h=)S7e~6FJdG(^e(fly!uKl159yA<_M;2apc*w1<zE$s6g"
        b"-(obMmIWPi$6VZF2COX6>?e-ew%OF`?+hZR<iWByh6~IzfjLy?;<z9{7V{GV@~~hcis4Ik(BqZ(3Iue^!I;0|Mhdl+CNACiRQeHSO3>~"
        b"%L71|(*A&T{7zt5LC{1GnV8lB@jQkOuk9+-ROXLwK+@1yEdy3p)SZ_OlB7=9b>R3poP$|h56$SwO-ZPb>f<KK;fS*(28A!lY+xludy@x"
        b"qVujDj4Wy~3GS^Y4`S5r%tMm~vsgdwf@VxH@JA2^dNts}kO<>{WoLQz!VaCl^q)-#Xhn)rnVSb~;OSiU7Z4F=yt=parWnhzLtLvXUT!F"
        b"at(VZi4ttxoHr6NoE!1jsaGuLvYMpt^gFWNm{;}vD0Lh4gWW=pT5I^%MDsqkd|g1>jANe?F`I0f4Knl~P(ddrgUHPa9)Qu=&njp3ne3|"
        b"z)A-j`j89?yq((y&yRoN2nR+fDK2fzl^Z=fLr}?JYC3m{qUvi8nLI_vKe4>`ca?T4L~LqWjuU&n^Bzb|NVm=*@}l#_G$TO+CG6Mhde^U"
        b"q2!=Cf(`Qn1E8@aN1S!&FGfP#$u>tr)>Im<m?2q;<j>V8Y%W}`TTe%{QA|T$1={P;+8&XB^PgwZl}gRf7}gu%{&Tzar*7e=$D@_KOE{d"
        b"e)(xH=ri%j@4jCB`X{}3|98IuSWz-r7#AB*PpB9ijnlJ(bx$e=v|c)QcYDuqIfWaP`}%eJtyf#TYubf<8VY&8jBk_q4{r2JAI?8+@@w9"
        b"KsnsysO#9D-!`nbht@M*&vFhyYFTX|wKfyZ+3&tt4*2=o0SAY2&T$L34mTz2mb2|1{Q0KS5MG!(jMx|M$athsIlY|xIMTR*Pv2PqL0Ho"
        b"0%Gio{<Id&|~i*J;~<>A1=$)@p|bvx!n_lVw)t5$~g*Zo(gue!Gk?>?~STob~t&1%fvCF0I^*4y=V?c=uoOVc-wdlFSC_@%D}bnj+0*w"
        b"@}q=kU(YKkcmMHx__(0BH_}5|N2$`1hs_#6#1D)+JbI8!|}R*W5IxCbGyMMs^rI(x_vV9-dX#?Jw~<y(6YgS$*gLI%8+-5mcvT<-X-Da"
        b"~HQ^^l(rf+^sm9wlPmy^YF_2+-?8mk)>c|fYW&1tpJVf1R%##)+<(e;RP-O0Ej50khDHGD-w{kYiO}f!=HgtoU5>Ty?VptnC6A4aKeJY"
        b"ZC6Dkp|(Np)E<J?j`u{350I^aed#V|a_EHK(dymA1xyFl`knqI;8b=DVNY}pUoa}Re1{Ene)IMj)^gOR0Lj72m-z+ftisx^M&`(PUJ)>"
        b"~&YNo=CZhSukq*H;2~n+TvvrONYt##5dqGuK?O0eNYIPJ^7b*FXw92~fkhW;tDL#y*FHs?>c}MZ}#Ru>nmkyM%Ik6GEN;qDo!BW6+B@M"
        b"aPnK75{-Yxxp;z`A%<mTC%z#24mg`SLhTAJ0;n3VJO^`q^JKO%P2p?^f|#NRV^8xJA7+AjD)p>ACA5VFJQA&k0*kezfQFV%@Qfa0-Wrm"
        b"MJ~oY5moNHOM4Lg(VbkqUQ=2zP&`NG+^r;=|na9MhB><r#c>BrHEX&MMtZYJ7wzYMY<;u}@yUn11{u8+q@JnK-seIn7byXIxGIs^Pk49"
        b"R%3+me$ic$W!cWBH@tLb9>vFSGQZkKfOSps^!u4wKuh|ZN9xK{pFot=%nLqVZj`uP8O+L|FZAD$}jqCHN5K_7S_M|`YA2_7){R`D8@`l"
        b"53a)j;`?7yK^ewxzgQZ&z`u#^WgPFJC!hb&luxP_v?(9j^2x#i)x*NKS_+paB6WV+{n6<*BZ|h;mm$<p5UvrY+Vbw#y(bU`WlSWjzz%3"
        b"yJNR%eWn=$--6NT~y)lWC{-cU#&?^k8)IraRZM@V)lUuHzCiO{jj`totpIR%w@eMx45%4(1ES5eagwX_;X{ZRU09yHN)Tws);0nZOsIK"
        b"Bw$|wVqVEwYv2`b2UNKIT_Ke;7uqQbu9&vi+(oK#<PpRJr^P8rYfE`|fi?oe4%c5m#<u}C!d0)VX|Icq35w@vZzj@=GaTZZ@@N;I*?+F"
        b"H=53Jg~XYHjnR!k{^=t1e${9}yPqh8D>F^vb>ZZil8gH9kBl%E&w2-=QofoHc+-e9lM@BvTuAkP<T{PCPl!y<Vbj&pv~i2&GxzXrt@qF"
        b"sY(f=Z$4Qy-0rk=%F8Jsh#!@;Qi?R*NXly+_S269#a5+81Fe=SecL3L9l7C@6$cC`ic8XJC!mA#>IQw^~F*b)X<Z`%1t3pdMgs*oGmC3"
        b"emiEXq+uu1DC<oe^d+-%NU>9!<(g;0-KWiGgi>Ty<EcZP^r$atI`_Ynj*cxZjZ>Ftl%5H3uZX^~G1;djYZyXF3r5#JWdqyQBq>ubz&ff"
        b"2Ak#jpze-kPP!U-RP8>hbI#^U(SUck_Fh(r$5m$7cU9uij;?vtUGwPtcw9HaZc-Fj~KaAe#&H~mF61nk7A@|mtX?OM6a|K6$UY{rO7Wk"
        b"yK5nz!!Do~P5ilwn`m9WRmp%`7`%ko~eMdYS7JK2W7MBj>4BlEO~D}ywLzlx=wTaEPFCcRqlFeW73s4j>W`sj94m{7#j4Q&oUrm!_#lC"
        b"<>V3?!a`$V`|`#I+9APM2f>>w-1DW{#&`MY**I71xFI5a8RbLrNz{w==s1Yr{jlXYCGPvyu%xubR<=cTcNvAfNp%s^~ZwWVPhI&cB#0s"
        b"1Uv~>=CgwkzCvHN5A~Gd7!hL`6e}G>eFSKh?Mi8(6}ES#vEC1l55ejZ-Mt^O^ocW{<zq;z})v<_jLhzM9Eti6{;v}fO)ZpJEj)(TBs(4"
        b"dv$!NuZ5$rialVXizW{eCi<6cT8OuXUA+-<1`PDtsB8db$NMH*bp<Qo!r>}OQ5|d3;g9GU#al=zu5EBAtrC--Uq8jn=q{Pf#DWkBdGV="
        b"T?G4bxQecV$5PG?*%9+V&>)NcUzpsJUW4pKhp?mAEw%7AZy2FDgeDl5aFLNAgBE@w$L1wV)<iYzNIkQOF(J^h&9X8{%R`_83J6|8>pkJ"
        b"{!T}dy`$myfHLQKM!H#H!L=r;Emyd(MRJnQq;f#Tf#VE)teD+RzZec}NPH>r@z2AIGU#y)7XwklbUX{Zz%jkJX=PSqwGRz1^xf;)ytYK"
        b"}s#Ep?R{-f_yAEvS8kzdgL!DBN}j&nh+fort?St_hh|^pWr(Z|C~_!1JDx{#vX}4RqBHfr>xzP{xe-i<I4;-gsBPfv?_?b3X&K1pEWNg"
        b"3DRs!BHw@8-HDmm}|GQZ2}EYM|2EzphNY+TB}y*Bz2aBhf5n2^Lyn1-L6X%v2>A3vK#kDaw=F0a`)-IT+8*Jh_eowy3LfAptI3pTyh?B"
        b"#<RI-IFwx_rEG5;pZhMGD>Hju<WsM)ropjT#zO?ZkGDpco$BXv*Hw7rfIzL}OcHH4)SyNP*sbgdQUE*GqIEzmB1O;-?q!XWw=qt%E@bw"
        b">#69vI$QF|_c39&I>sNNY^QO)24OuJv=%Bfl${0P3xcBbuY_$4#*|@MT>1vZU)gjJKXyx>({L+#0f+aGNfLdkGan|rM78=1FlCMkk^TP"
        b"@r(?HbOJ0%MvfRW$jV32HD@5ZP}x!CO#_?oOZx@VTG3Bt`TmAJ=0wp1x>4$Zi+mH-7tt5Syx3Prsw<IB@Um}+Wq#?(q?9~cl$ERjiz;}"
        b"n6WZ;Y=dF7!GZd84YH{`GlBgSIJJs&sX8N9^@$=txP~(PkFVWvk;1H;0Q?=iJ$cndR2nV?}4E=qhQ5y>*b$f+FZ%UMA*vEWw&Wc}2(mb"
        b"^6Kc=PblU!nQ~c#wR0R+&v5A7VMeRyw&Hj_?vcMXl-s7z0T_-^5;joR3t&YdZBx?fol^g$(r(>MSJ5|MZhZ3QXIWaO9kUW5Rk7c6#Jdq"
        b")R3jQuX1@JeWxf*p?7VBIa_%dzC+q>RZDTddF5y_A=4edYKX8?C42J3&FX{P68bUNdzv*sFr6h~o=vf0;!^ejBn$;_L$uFT6FP=!(5tN"
        b"lRh_lW;lj0fR$4xzuB&KdBVAm%&R$53ua}65yYn(ewFx>7Q6mK{mc%t=ra)r;FRtE#xs5$*_dT;A949d*G21aSNM^QVW|0{MX0c>hYKv"
        b"L2#f-MVmds4yWHSxzd1212TXjFkwfD?>>el@PU9Il_TF=v3>-SU%LZTII1o_=%jIts5xv;o5pEHp9<iXd~&%Ri_r)z)7Bx=7D)noOtqM"
        b"os}ukH`B|CI97@V_iC>dYEoVHjAPA6b#(S)+4og^XZij&&(#IVOXY=w9v~S~ZVz*Yz{?F3A>Yu&0yJU|HLka0Ym~j?L*3@c?+Qm)vOeE"
        b"Y$^7rR@&?Wad6!o3)F}uI(4~L5^}LUfXt=ntlNCwb^%a1)Afjn!^MvN(e2cmctTH@@T;1ZMY>F!iQ6!XhEsA2|;ZXmSJ?7l1z8As2oYt"
        b"yRcaq>tJ<UMT^+L+d*a1x6?PAvAFnME~rvvY|W8`$9Vcr6PC_`d&IP`=?KR;C%4MvO>8TchVD;1T8oYxV4S>pd(le>JWPE&llQJ6$zJV"
        b"aADE-sFJ-r(U^A`#bBt*T6E)wmB*sZ~%`D{LEm2oLB*Qj2fXWJlP}4?R9JU*rP&uaD*S?~L3v30{5trA9_e07Q9q8?R728_H_rTKKl+D"
        b"pJQ*eh++NkWzo7%6o#I0?_rgC_Jn8H5t*8139{H{5gcrdwIlF^k54B*;Y2dCSssFgDv)wH1ketu0SeU?%v7=Fc5CD$$$b<GJ=M$~J0FN"
        b"*7|&l#fB?s-iT_vNU?w)zy5mMgAb);{q>NA)b&pCyiMc+Kfxoh0UdgM+CI$qBs|?2TOX^*>k-B(!Xgb24J}CTEE>4C}A>s*!c~;bR3Lr"
        b"cq5&iHL5t_>Hn9;pUdrcZ`u67!<)t;1p{+@{->w^r+=CWbhpy_x|vWorLc9e5cekx3r#5eQ4VLewz9Ehl2qg@mmKJu>t?Jt#nme_VHq}"
        b"1oGof`ERg4UxNo(Gv5%L``pI%U)D1l)++w?>8FWHO%^Dl?=QQ+u&i^rV{XLKC9h@H%rA5+tgO1xg3Wxha<Sgl0~A(ojlDWf_UGAG8}LP"
        b"e-W5~I$#~U^qvz5$NseIgTB9$OaLVq>eL3+~VtiV;?TmVT_~cCW4Ja`U5>0&P<-l?n&&1yj&9)mRch2v-Lark}r@xN@SKK>L|CA64=%("
        b"N#zGqSkBa(S~sAhw}?K_<CLJVr~I_Ci2+juno#s_k%_SpjCV*2ZblAhwX$HKAiT>iARy_M^X(uMkODMhB3Zqd8c?@ye&qra_YUPW&L-^"
        b"5Z2>*mW+ehoE?f9QI@^YYRW_h<B}@-t$j>Gv$!voO{#TLrIb0XhmNM$)iLA}U5NL9_@N6dl^&hD)0TTJo~1a%$ZeY=X%&{OPI+Cn>No$"
        b"=uG(Gab!9)%}k0K3=|ji<on`;~AJZPAXuTXOk1{s*AEs2sgX+pjSaicr|#wd*Y26x3&2%p95=i`=yqwNKWJH__OLBymIITFw>7(njL6v"
        b"Vhpw{&y|)yTSa9<VCH<LI0I7NmOh-tl7Q66g}7MFjiPKs#EitJNr7ptqj)hqtTM;$Oz41zMmOL_BV@YN71vha5k9vlvFhPwWG5{64Eyo"
        b"{UH@1<R&R5su#b}Rwxf=#?+^|PzYgj0_npu%hIL?QsiS?klTlMGn(e9`S)MBp=Nsy}=L?yVQRAyBeR930D6eNh%1SY9jCo%?PbzLm)%7"
        b"mQ%=^IJOJDBz`qP7`C!n-OOLU?f?_as>yU;$XJlxHhxPO)I4v7Ir-m`9oLKH`YgtkHUgAWz3_t)o|9eQj=_DopG$FFWx6{d-d#5PmPxG"
        b"hu^uC$z&#ZhIp(kl4<(`(r!>iD=ys9n%T&&jZ@Y6fN!9AImBRYa~ZR@=U`=}&Z~56&thAzQvYP_<4J_9$t}^|*s!iHX`jfCc7;(n1uCq"
        b"{IBZ<eKLXy`jZ-?siT-iFWJH&)DXmxNjK1;;1x?fFeZGQGBvmBbq|;R3zI{t6eLeM69*6ajg!bm*LY@Rl_Hyn<cjt%u2sAf19u~vz({T"
        b"ZG!ci3zQq<71AJkb2rD8e1M-lOfoPBOzTiZpggf}tX;OhlD)Te<UU?Zm^+CwvIff_S-p{?^7x2(0MJeJk@&ryNis}Ngb1{aLW<V_hfW="
        b"Cl$L0WA|JKs2+>f6K6tYZ&NTTm#JuBXnz|hMHtRKJpPT;OrrCWGCwUhOs%W8S6TU~OIM?yt#_VCYPAzG_y$_eV@IO@MgtZnYEd9BE{F^"
        b"oQ)mcO!^uw>wyVf6Zzo#zBfM%)yi{#Tval#f1O53FApKdJ^(RG<68*S?Y<uhV^7Sywp5eIHRs2I%Nch4HUlK4YLEF?X=vLk12=yd|fXP"
        b"mn}ijcZu-h?ez<#skErd>T6j{MfYi#RqFe>4A9_BgLPDb$JnF1qVs6!UXK>gC9tlMwjkyI(10pqVKfnC&lJZj!dl%%O~f&=TZynIw~8X"
        b"oY|g>ls71EOEI$ZpqySYD|a6VzYI-@uFc@ML2z9zBsL6r#%L?w-AO&(B?QJgqI`Rm8nIKXwmf-p&fnutgA&w;zJEOGMFoPd<zH|J+FFJ"
        b"cTK$mJm~${`5Av;kGkpii#H7)4=tU5XA*8f5KIIS95=<fY5UFbQX~nGgrj3~Dr5;Q5$R;qicT-bgylZEZTtptEBi4;;pk6uCK>az*oUB"
        b"~(5gEjuIM%qM|qcOYVh?Y7e61c=lfHixF39ttA3{W;@)Qa%T;szmt5g`(YBZN6+mz9FI{SB5)Itqe;9)^C1R-VHo|5oL$VwP)>ojk+3k"
        b">xx%gpeY`Out&I|{6ZdY37M;ascamE<Lo?8~?O=H~}^@CzsXC!uabm4KRDZ0UT1;3O(q`FcMlk$M-s5`=<>#h*Y#m=+Eu?Kfw`e7gIk3"
        b"La=nOP>QU!j}>mItO+<tsMpJYx{owr01mWm}u=OAA8|6*ge@bEF-|NAyM1aE&vl_MMmxG2BkcYvgrpE1p)o?HW1tf(|ssH!W9a1g}e6_"
        b"vs@zbLT9BK&^IXz1{aTk6vmGpR+%}tN2r*`tFkNzdKLgjekd32c`sMw2mT#@u?y`W*x4D-iQj?2EvWqZPFMe5KkF>kBe;HDRtq_%S~Rj"
        b"l(fGznRU@pl8M^poK-ld-}#8<gX{?z_)?X@=zHH<86S7rAAFm`_8+D@2s4(eZ^jeky|EuaYmHUQ-?rtRgujV63TzHs$0UAUvHs8cXbT^"
        b"OZBpS{%LM(jOm&H~t$cbwn5BWzGvZv}+vU;iL9NIU?_P>chlKA`=5z!>3A4JPb@5rmE+Zz)-k6sAsOmiNv@>!8F;}b~4(v%Dzq<&Heu!"
        b"SqORBa-HKg8o|F#Q$60+|h&lg=9Mz-!g`}V;Uu-J$%VL=GvKq)j+(Ki8GDN_=gvgF{nNlOOYT)vvkZnl!*r@~`p2%k5nVl9DVYcY}2Bm"
        b"8LOjr!c%Ppp*2c<idk)=jSQ@d1XChI*Kk7kU=83%YY&<=B#hY^bB#4tc$I8x}4M#mUdd9#B)i&c{AE4Ls|2z6RhJEDb@&L6B4-bZJ^7K"
        b"s9M746%AfTgpc__uI?JlBs2#O*QL)@mg}q2Yk{=eJ+#a?6Z2;=KPHnt=w06gN7ZMD|w=qwdt{>Y!e$+=XWbh^4pB=mmK+4>QMBH!*O7*"
        b"XQMtCV<sFdfRB{VvkR({o~5;ivVjr&V#g?f%jqQYy2jKhHorzgTI(Kn);d<S0z28&Q@2{QFcAzC>)b+Mev7hgtM45KWhf_4j`i#5nLDD"
        b"nqfOQj^|S$O?Q749i+??}q1ZKCpNVG^4hQ{LZ6$9SY0TJc3#>YP&y#o_Vf=`ee|Rg2nTc#2C=I*KPr8jy!pbB}BYpNZJV}gVZP5CWb7-"
        b"?(;aL|Uc7Oruyv6Ho(X~$PD!1Xn!IPC{N}JEMXALfBPgjp8VU^W_rmCT<b~d@fzn>qdaoWy~3N(v(YuA^BeG^cAZc)c@Ip=L{@&Re{)%"
        b"n(;!=97!y7)qk|37$=e~0K~w9UkUXHi49e{UdT)7!)6K*PA4ghs?IXP%Ze-|+}rOi#>>9D)ClqVq5nv(R~Gsp$6OehBB;=mXfx>bvz{r"
        b"=S-ZU6fncyo6hre~<n2zPhGwO#0=EuQYY9{xr3$C3lPQJk^R0VD`_<$_JKFths5K0+=`7ocdPfip3;d@GcFtty+;-w$bO2R4?w)5$(ga"
        b"wJLwj2FI|E*%i0o&x#7+G<(NpL9J@!pm}|Vt1r$!KShfODV48Y=WW4K9fx&I)K2vUD0$mGdcv#Fy~$0xo)RX#BnDm_Idl3h0VD>2Cbvw"
        b"H;LTj(WEF+e1mjh%64(=YP-VqhU#@ut&sU7+mqRQ`rkq|?GLR@=Uo?&h%CZ}&8&-EzLeHz`GM3t~5V?hQWtGxK;~QQG3p|0%h!9)1^og"
        b"FC;+)q!#`$+q^vsdCrzPQqqMiDeLGRtYdynj0sQ?WtqS7%!icXAP5@_{gluI(D;Uk?4w}BLBl}@T1h&CK=YrQ47Y$P5|SIesGs!jMrGx"
        b"uP7<A_;l>OUvU<mcJ^^0ob&=0CnuaC}pZJOdXu!Y>DZo$PD3?j^0BDhd<XCu6%;gRh{M<$X2Yj_lXK+@j?<Fwb6D7+F)z0i5B*RhHV}o"
        b"aGL6<CS(7Qxn|on&A!F6b%74VQ0BhdwNzs%^$FCjmmdV*3Ub@3}T(`?YojO97xc=X*rhdUA)<N-(I_v(UVTnj~9QF`7PFeWEP^*USIA@"
        b"KlFMUKi7O0+eR;%FvO9wVj!tM{pbUhXQpLL#w<=MH?fxHutu{&;sN^U^B9W(<=s$<2X<FzZAjm`Rlm@R9^Bhm6}6wXu&IcuYQKAb+oo$"
        b"CT0A?M>R1yNT-R_aDe%Jlrr^P*>-gNREz0Y>8h(whP)!PIU**2z7L#Fz0qE96^37vUDR*4H(If%*?r}oR1klw}JK0OjuUn}u=#=%<PZh"
        b"HBNXb?5R}HYSq7E}Ug_ESn9VI`nw7f7i7Q<69?Js@GMD9qGHOEUaJ^?+2q*eGA5z$!BvsGIgFLF5HVBZk3nY{o`r$S@y-$NdjhqCtU8*"
        b"8`+TM_)n@k6cpjQPupk{gRT$7Ib9&Hys`!t&6xVnu3NG&1_zhH=VvGuwcYY^>v3mqt1)t1TWZM~`%iw}XUgdb8Erxi-4v;@0S@5SW1I="
        b"#W_KYoghTc2!-Kwa&4vW1bd%fCi-(3Ny~nNPhcXCX`yCKFO-v>~_TM7l1YVi}6#~zv#0=3$rVW3ORGQZRU1nO=fCe9$6jWOk0c{)gFR$"
        b"qrZkRx@Prq4Y>8r9h8JvyS-#98uO`IcX@7ou&WM>JSK^cid!;nE<;yWjb~P#@Ld62{b4r<fw>?zi{dxW;~e{02^EE!Q`&@J%Xyi2kY1o"
        b"|xVb!Qeh64#%7@!l6tcy3)AERtZ8UdC@w3%68>5WX8Ou7y(CH!64oJ4grmbs5OI~-dpR4bx+aZdJk8D1iYCHoK*mdzT59#%~*6w2vN#w"
        b"UzW$neQ&#`d{6DLUi)<KJtmUwp2paqjFd$J27gh`ml^w_I#U=l)rO%Y4sPyj({LYJ*%%9_iOWOhjwMjm&YevRT7DT;Wk)C8^!kIiW{a1"
        b")gM>C|;|1TME~BP_Aa{RkAZ%8RrN(9(i>&*SNv_8PVQFtk0eW-Y$c$d3+jc?bLGJBO*sck^}6YbIu%96hjg9H@NHzHZpM2N1ag(i)G0C"
        b"$FmbZ0jOrVqC2pv)CqA1m4~S>Zp0j-lOpNG<`dOuzP-lX4>#O(6H@Yxwi3$C4zLVZ#L`&jm}}r936gqDASce&q_O);`;J{dw=V|aN^1x"
        b"!p@c~ot{heh^D;d3rR<ET}93-aMED@3?n5Qn4(h9G_eRqmtf#VgAgiRGU*XmZ<9v=k(HSl8$M)nsg8_0DBrip{e041)^f?=ddp-cs$yD"
        b"ub(wA51ZOCYh!YpPJZ9_ljnwIL_vfU~eB9E++KxXYfRwKZ<GtsNRc-HgSf6sa;Sn(duEfAen*Gi9vtjB;0E?vKP)p6yenyLIy42FtdeZ"
        b"<TW!9MzGc<Fn&7>#?589X+S+jvne;g$Jw4z;U&mLk0jpA5P{M^aeF)aq+t8|3tG<K|Rr@a>?3<Kw3hT@2K)cLm`Fh}s*(5fA0bYkbl+9"
        b"R*9;fKi7k&i16AAhee`tdu;!W%Ro!O*Z4DIFoRikEN!q`BE9Hw77}>8<mYO?%U}qU@sIxZFBZdUpD$T(slxUn<+O20oWCGb?6=h7TX9C"
        b"%-^<v#*@rpuxV?jP}aGU*qFgf}FXZ-cx>tT<iC~O+WtKl>ndmEq1M{!wbqC`bT&KA4q)t-QVZQKkhdIFd`g6nnFOyrD%2&vW&vPWR)~4"
        b"%QLB{Y_0;k8Xs5Dl4Ii0%>8Q#xD2_aG9ov;HIctgSH*4&7_E`h>3JS-RnjBb<34qmplvd0$#zqsV+MoX#*i5UXeBv+JMDS3=HVUtU16_"
        b"uBJ_!`ow2`#Z`e7AcHJAA1!k6~nX_^Qi-A)DGK+Poe-689GfP(nHvRPZHalj`w1x5wO4vt-?X9#0q$5yW<u$5~570v$;_E9;OAQqfTy&"
        b"lkdiDzp&Fa@hmz~2?`J&p7AGnpp+musyo@?*TMic%b<&|FZ>3vsSMRMxMq%ar6`|jJbowtAF&BIHfgr+hCnwYs#-dvJ}Bw^S$hYrYYQI"
        b"O+N9IPCyj19l>7Om-A6Qw`GxQYui=Yk%^Bv#4VB6(}nv~~BuW6QK5DeqxuRQ1Nqd5i7~X_u<_R@y}BR^aZS%QKVwJpY0I3G3@;H4VYuq"
        b"Ay<FQ`<W50tqnF&zMFn;g%)HR=QY<)gzcKBAP*mk<C`Qn&GTDVWpPpHV!z^^4zAa3fO#}MgR;t)+vFUeADKXqM#g_l&IcM&hA^V^M`_d"
        b"^2W+RTY`D-)ns*HS(MV2rGh;7@gh$a<9mm9N!#s*9(K*?i-==OO3_3}W+_00p{InjKFTCUAR=og=)HU_Ndwi1$DK<(5T2Uo(BoW^v8{4"
        b"Aqp@4XwIkewGQ(zIS~_~LmTOyX;P|^rk?VOu{Jt^ga7NZNa%Nriv6D*bnR|(-?TzHl?4!kI)9HCdf_!$^^2)2M+`U?f%HLrfdrqGBM*>"
        b"SooCL*~rc0M+4B~!Ti;QWU)vt>NTID7zm9<gjp3`Brg>8dog{Qg_pzOHN!FhzXu;5tGZt>PA^M`ifD@7*(Cwb~9Z$XpN?0a=-P2H>QSm"
        b"hU=!iL#f$xUfjhmJ|o#o|l9df)cqtYYm=bRCG-dEJ)|<p9%5Ew~vGgN~gQikE4ce#{(dKq5e@wN$396+J)Lj8N(LR=c##Lt!-yO~Dt|E"
        b"DrsKm)9<<ga*h!RmHH`>04hlz$O<vf?Hg9VRZpym$XvuHu+sen<L6?V}5$y1b%0aqv&j`$%rdUBkr?{^WtMud&dc*z(mg^i9FRiPT_IU"
        b"#J({;b&Z2rCDg+N-3_BEn$p5HW4rKhb)(QqA5oY#I#<?lC5swcod|;P7?(=r?%|FAur*z4&(SV;v&B$w88T=9xfrs|-1eb8R?Y5AlEbG"
        b"<F5Z^RXT2(Ka_aN;m;ESd=FVVBbsO_vpp@Q;{{u?-gOh@<nkpisG;}1rfIrWzM2`_uZ!rdmPurg$a+srO711OR<{1kTxfqgg|6Ut1dqg"
        b"CRNe=}tkjnw=18Br!@!j}k)mLk%FI%(JvBO~*^O}bxE0i*Z<m;wK;R4*9xG$_)OTX<;{F^s_cA42SH!#hTNpHQi956~23`?y;iZ+x9yP"
        b"{tgyBCr4VRO53gRR53nu7>Y0AEG3cvd@_Mz)=tYV8&pekeR3RC=vN)E($rXJO5#<7ksxq1i8nO`Qo&iN5q*TS3OLiUP^3?eg2p_s&7QG"
        b"4)AYeEuXbFt{)`-_HgXXIF+etQqC%8Xh&=s$i<PHmiM_fNX0Sk*h6^<#yhtf2#^dY(|)6)y~RMO@}YQ;2$0wVG9aLHBF`puS*IKYCHFj"
        b"$CmO1wU-xHm^5-~xzPhHF4}fW_VP|(x~@9<`S`UkCH)-;9sM@uJtYIUId@b_-z0`S!58$>NKoFm3M*9i&>>vn+L*>_!->ipyO%htWdsY"
        b"{t{wGw#nZVB%C1rb+sw$rZ{*xO*pcA2WJY1CFF_`)B(8U6CoeAsn*7d$9sR4}edB@LEuD=5P~feKth(os%?t6&j=lWNN>|E@-63F7Kq6"
        b"1*i99|`NZ{(U<DNbPgrmW4h}L_(V+V~!HQNmZE$;7$dm0YGzR~MqmCLlUOS!sSNGqvN?>>4hDe`|FajsE!rcz5YE&%h#PxE!rg)wiA(O"
        b"uu9WJ(>|o2%!vpN3=MA6~M`EKLPJ{8&5p3KRM)*coR(1BOT1+ZGmwMmt*P@ho6)th0r=LYR}v2FAOZ*~=0+aaO1ApQx--h&c?cp}T2@<"
        b"giy%qb8LiqlUZWwDmyCYo^IwPf_6%Qf(5hT3vMBhOev^M}hPf6mMl^2Fz{*dQD}?5M=xLN$a#=Vrd;Uc{3k`ZR|@2h&|)nUeW}CN1j~c"
        b"^fmG+D*V){6~=}L)Kps;deNfvLg6bKVR@;Y<{QJ9J$Vbcik&8{qheHq$ngX8{M`)`cKg-5+?k^5PCnWkscaS(>>-y}smJR{L1P#0rR#7"
        b"@|6+emHY}-%E<9^!IZ0zMQGw^~^O%F%xW;}eb{a82p<%c)@RnvWhesbo%V%LtY(7b*SQ?trR?YQ6TUVq?frhB7WDJ`p+Y09;Y5-ES+N-"
        b"Y+nh2JH<q`Wtdxlt*ZdhO$*Q%{)<&8Zeye;1m$1F}A9d~xb*2FB9<u!n!yW=xc!pB}_g>@#>hJt~G;l=h9_DBbQo<mqwjsl%?HQY6#Rb"
        b"d%pb=9hPL$+B`vDqj04vu%%G1WyNJKs+>&3N_(WEs2Z6ZJh{hh}-RO^~@y*)Z-*_s5?~PvR09N?IqKTiV{N1BS5rEOC9CYB-KS;aVhD;"
        b"iZL_vDvOb<5Xmo?l1`$neSd)7@q3_*eeaQtj;0jYW*6R$x+O7)D2o~AiGMwY?-c2Z!hNh2R2K#(i}3pnW4_8@fG3PVp0$K4|#;Zk<%0{"
        b"&GatC7FKKaQ?RX}FE5CfsN=Yxag^_oT)Cd@(ZdQ}WmTQO&|+GiJ|Ml_2siA$8xtdYZbv9fTbgG6HIo7zLY8M`fM?s{Aaldni1dp1SkQE"
        b"M`+OsABqt#zEuu0EPA`76(1C4ON{o)o4INFTJ$_gPD_XqM$-vYnMLnaw49R=IO&Pme{WYhsZyDe9h4eW(`3a9w_w@dY{CgVqSFa?p8tw"
        b"R(>OU3q>cmU{O{dbPC{nRx2}TwfO_OF>A43Q+ki0&NAJaP_Z`3afJRl-=^We~W)YCAIP!xmVx()t56GzxOF1bQpr`6lKUqefa(#M*V>)"
        b"O544Blng$#f=)6~Mo#`}nD_+1?fXIVQ!uJ6f(;y@=($%=&N|_qIPcQ?S?qKqg^$_|(7T4iTNnx{*7iEF=cFoiuBakXPbSSSeWiZ?(gw="
        b"(Mu_2wa#x_fcY145%%VBd6Na90P{O)0$hc<BY1lQykr>2;sK(8NIYroA0h`aN-ZG^F)0kb^Hy=qAyInFYoa>+(8dr1S~GFxg(r;wU)Os"
        b"tih`QoqJ=QKR47(SaW&wto^-%F2U^RAko>d>fIeXG%!1_uU-r5X9gTQB<0b#@A3_}!?^rS$>+LndqmTq{%!lk@mqy|;uHD1jP~AI6C*S"
        b"Im!E$vZWKds!E;+0>g3%=`R3&JeU#Xm(x0;0fT<?<Bn(<gfRx;H<;+GfGoyELe7P(Rl+}<fSm=pmjPb*T@x^KNG4o5^tD|AO?6p*7QAG"
        b"5ky3hpr9Jg!4^iW~WNqJfLto*Uc7<s4m0f#1^P3-)7*kyR(ZhrL?QDG^#pX&@^-&M<MzM@8bp`U3<`jex>H-r>b0+Y?~30P?p9$L~jzL"
        b"?1bL&`FG7si(3vOui#M#+3^4`WnXE{+esjf>1)(#>^;=|v+E+SH0i3DHHe(0aOXHpk)YdZ-yTyi9o<`K-_mRNhIHKd2MX)HAt$-`AZk+"
        b"l!&6uR@F~_wPm(w0IF!UnG4+sO75^Q&cN}A7d|$5>^(JoDm|>t(admcX5a1ERxAGx7NAA8y~8d8JX)=vZq5e8=R=?;TxobZZK#$;I;K`"
        b"w^M3o)RPCrdRIe6rbMtcklx4e?d;pr4r|&PsU=g>nj+_kZZk_98<)CQDvW{kFYWq|AxDnrY+5xMcUpL3vT!sMeHtU^r?xB!XIfSK0TF{"
        b"zscxHHtFrJ0#hT@IYxNwtz`VL%IE2=6B{pV9&BlC@Dcwz)N>gs?><H;_hKIwd?c6GMElkE6oBf#yM7TpAr|@pe0wak48&tQ`mDMz{7~z"
        b"EZk}3$1hVWpld^Boz1qw7FnoE%_Wzb9v>UL!Vn-SMf$*#bG<J+j@+no(zjv%3OnikQ{2Z_RB9t}bgbG2!_o06rW&xjv)+zwUhqt);`Nk"
        b"dWSJQp{_nOeOhanIg0bT&MA_BE{Nd9vf>)cTYBFI1%AAm?6<G{8tP&TW6W(N%x{tG=76H@rNzFvJkeG8YGhOJdawYqS$TFeX@|t2-oJr"
        b"fFcjZk12y?`}70Xl7}x16RK?q3kj6ET}du5oD)28)`CT;B{;<yF{O%n6&kBv#hR0U3#m#8cCvTq{)j)vppD2YV1@_A0&p1sA?%Ji%!XX"
        b"iH5?;p8*&I1&gFMp=h|~GG2cReY%`qnzhzCP_dLLn8{YH{)<Cu6XsZNO6_cdy{bLe0v7oq!ZkyQ%g|WAV=gj%vpUb)kp$O@_neSN!(or"
        b"3m>~21Rt$PRB!4%#Chg#Pr_M!&d6bgCY2%ZJBX{qFvd)SRO;gcapc#3~{`~{}i@8PrVsF{M*%k35TzhPKID|Y1x&^yW$56sLfPd3}Ba0"
        b"DLk7uZ%(GNS>67ikXhNPR{9X>1#sV;g(dvJG_^YZI1?UYWY`4|2-A9jy8qOU3Z@;;aT^s8>WeD1~MpBy%|fl&7fn4IY8CQjAX^mdWP`|"
        b"7F-^3k2-vHC(-9=qyQGNyyVDQXx^$xVV+zIcvprxLig%a@5SbD~BNw;)~|uT4u!1IeQy36amTS3-2i;l=X%_ki?iz9I(PYNtCwBlPh$="
        b";N#hcTv&>=TI5zt1n|SlwmV|fyB^K0`w6f6EH4xl2kg?MCQTE);PHoKDxPFg~+q63aDyK#j6%}z73g^V(|(!G=ehOURi)`eUa)zt>Cqu"
        b"mm;%chyJ{<%CAVnwIw}`-d*e;*Es?4#`fm3r6;DMqx8M%sF-Pad+7b+g+!NrY)di_+-EheXFNE(R}7#nQVErg2uzu+6dGJCGc9e2$T#&"
        b"7HYqo53Y!^cq>JsoPxgr>zd><|5q!K{CVt+j==}wXb&UH?^yQTw_{ytqer6JOf5l}(a(c>~$G>~u>&B2jW%0gUz5ea*xp>yzbizLxOOM"
        b"`p;=55lx-zx@9L@V1_q#v0#J&Fiuoft*|3WSF{J~nVs7AXLg1!~gB4(Y|2(xaeN4owXEi_;kZb=LDfI(9V>6E#K>sgzk65M>*F2WnML-"
        b"o$3J*n1T*O4>CEZ+g=ij(K2w|&_M`$<U0tGp&g;-Rj#0@Oa3kR?gUj|a#wejkN2spbiY6TMU@m!Q(v$AvwRDH>-DZ*yqN(PMs5WA`fCT"
        b"1H>=IWe0$_~>4)IIlrzDP8IEA{KI%cClNoef>z%iCK~8NtTq<BY~al&iO#ofg5+6z<70P7&dK0$+w?ZT%e?^NO0CsU32g-K7Vfg?B?#t"
        b"6GRw~PvDOCX&_n-UfnyUYjm$eL2T8=qN}F?JX);ZUE5pP7dX=vZnU+hd#7k5^+K4jYH*YSmsi^db@PSMF<s{=-ppZ2tX=t16#T&YbbVI"
        b"#(O585`)ckm^jT-z`xiD}plOJz2+KNsDrSBUfA={*`G+5Y-if|RLL+PnLgbc0NpN%-k5i(`Y9g;?mh&+PwmN$iY>&6aRS23XIT|E3W5t"
        b"nRtrRN#x!Ul}h!$$BGZBSL_iaT2mONdRXgtZa|0t}LcJLUa2t>v7Pvd*`4nw?Yto-Ea2J`cWV`q2TLhqitpXiH&a&hzkFxWaYH$U7qur"
        b"R`0o^59>_K!*!;+e`0ph}8IiL_%&n(3C#YT1g8pcdMY)^U1avmB?dVRzYyMJkJ6V;wO;Ycgai9Gu#U3~X_?XN_d$yR$YY{cx%gn&?y}l"
        b"qY$)$)GxnsbDpGi|p#*`Ch%4q6A?9$n%%L&6_vLrwEAxsz|S$;t_OxVgqeM<K~X9qhWZX!~>;|x%SjMyBs(M(q!`XO7|B>o!d(ns`9e4"
        b"o^wPgyBX^<A5_RL8%w~!kp;(Tch-BxTISn#*)7Nh|6%0{$b!4dNSA-e2^62$hr8zA#4pFK)_;4{y7{>Zz+h=OIzogLikGH!O<I(snV}c"
        b"Vl)Ie$nii_G%&=VHF6C3uvs(d2R(9)vF|$$zSFbatf;lDRIo{?$d>ibr3Tlrt4Q?dJbGI{8ldL0fB58iV+7D^>^qoa;&3QZF=R-C{Y~*"
        b"ngkiIr?5d|XdEu8uuUvVA*5-go&!bru`C8JqH@ySqVhC%4{Tgb>m`BbakBRJSxK0;VY*KI90#pH%=ziPUgf4p_|8qRFC5kFO~EBCbh6P"
        b"Gi2CvSLx{ExYxn_w(^1>uK*U3bAnj%M}4?A!6vq;~E%$-(cTiRFbq_BjCjVD`?rtLFWyUx1$Ov98gD`jPp?&N>ztm>b43Ydb(I(h^zL?"
        b"D9}{jii_$Z_m`Tb&Q!LapGW+p*ll5PE@odIF{@p&UBRKd13EBdZe?;7;l?sB`JmUh!<Y92Nz;Z<31^9i0iL>+!wy#@=cmr$d8_`ZoRx4"
        b"xOaz_Ou7H;i!c3dU}&&oW}tn#n%ah|>Zjz@u=6WhvE*FTN)jizLRLV^X~6)Aa-{TC)bs3eBC9z8tyf424T#7Wx|A$t{F5>xAw=91G3BU"
        b"rYL!Lsr;lIS<1&{;;jU8rJ<Z+JPOj+@bkgSa)!n%dd$wBaiT1m{{Guz37ckccAAALjjLvnB%`f*XFdN1hl3sBmYq4HBQ3BTWL9{@rYzc"
        b"%H=_j+YGodiMqfD+@F%WW`@xrONrt$>1S7Gzz8rc~xH8Igok3d(1Hw*Gi%2-6C#~tJ(ZCi&o(@C?csIDE_V@zfKqn6|_ehBh;V1FZK&o"
        b"c8Qjk*R5%+3umS@Sc%f?PJV+`gh%oHj{~!;B6k+gyt`Y~a=<og+(itCkv$r{7J`Z-auxSaDbVs1>#5rGvRUu7Hl1b#$1W*(Sm?blZH$6"
        b"4mY)k9M51<vh@m5?asW;xqhb_QpM7DLS!7ji^4!9p_Uok~SUtEs+2m0mUGj%CODlr6_6^E|XT#LdotI3QFSRrs<VAq6~g(!hlw%Sqh(t"
        b"xUn0#Rf%o-^hmX9(1~V9V2|8kvw4q`43KJ23@@sE-4T*T4h~5J%Tua8WAelNxjWmT&+j(YY&<EB=639C-Ag6ekB3dNBM-CpWb(n+!1%;"
        b"s-y|LeK;eXyrYS`^3nFJXmk|-l3UsMC+mt2aw5(Q=keL`uj<LkEkr2Pet!j-UqpZ2o46HYC-Jq)8=GofvBEUP5;Y>=uFDX_M#O+3<yY1"
        b"?le1Cf~Uw`!YIONgt-ay!MDrhXGSA6nh`Y@2T;A*_M3-seqSZW)Ff@~Ggs>x`6ix5$zCh_v<QyNusC0vwi%jXi;ChbcVNljX74lKDqoa"
        b"p7O5-bztK1cQ|=rqF<rAv6;r(_qJCEJnsjTc#E{_*%7=L}>Zm=f}2IYO^6^{%WJEj~Vw2A*cdjn%x|+%26AZ+Gn<4gwP-@;H$%=p*pPw"
        b"7ohZ7lPO5dq&;sjUtX3bklPv-G+vdo!w%vN=#)t_a+y%J@si_MaGh|;q>!0M=EV4I3>B*FU>feuk#jmMyJHQ9WvPitM4-DC%{W|Y#HqG"
        b"0Q$Z_`lfd7m9OJj=$7q8+_CcWpgHTC*Q_O=ncgp)E?sI7{R;ss9?WEvKsDuUb6G=@jO946wjvwV4w-k{4({mEk<4(A)1FiLZv?PDD2qV"
        b"^!d$m=J5`Cr+kX&%w;mf#Lfz2~aQW%O)SaX}+U?X1rl>3A>=^%S?7^G$mv=Xfu-$sW*U40XOPEk|@Z&rc+o@R`>*KFER(f5*1??!rE?6"
        b"Z7dVp;=sS$cIuN$##DZwS(!eds$4*9fn{WWNASifnVJW^zIW!9%(pD}kul;SsK8?cYF{<K5O)R5sy9vfG8p7pk<bMM1)3|0IIp6WU9HC"
        b">u#zC}kH2W9Wefyu_cDHx=L2rWg!NtwK|CUO=6!{>tI)VJw5Dhfw{#KvpF*J3Mj94!fUAytdQMX=MIwm;HyR$E1pF`K$AnyY{M@k*K>6"
        b"v#`OsIo>q4AtKex4A<Odg+JCXhK79VCHV|jm_Ra@&Tz&s>dIEZFzRD{fl*Ad8U6_#++pg$XQa;++f?1!VDPOJ@b+wi;`aLUFp~`>@L)Z"
        b"hjCWlYUdt%y@<9`i`AbNE*6i7Zeu;V&bI4N7&qr6otgpCU8mtU5A36v!q#&YGI;zNUGL&{$AhmZ3EH^Bt*n-dcMbyLjX*t?SalS*d_M)"
        b"uFlML4%S&@OiHNDC&ktY+r8<p}Wv49+^|$NQGK|9}0K6z_$KtTTX;t~;o?3JbzYQ5&>7>-TMvQ(7eq*h5yI2vJ;vqm?d+h3ZvU_vgY}("
        b"n%Y#9Zw5|sP9SykN040t!^pdp)7QWTfoJQh#PsZ5wig8>#?(-Kk|uud~dWoA^fO}-rLpE++S+cIU^w-qJKi`Iei*)vJjr%lIBoYHuiQP"
        b"IZwEFPq1gFl|m#s7l!?>eDZwAF8JnV#+G2m>Jc6$2Sc_yGF(WPa~Dg6jJAceroux7@I*m_&5rqmDG;%0D9Y!#}-${oVfGi~om7fEt|n7"
        b"ej9PUl6%CMjHZ`4$5AN9geSP44-Qk!Le!Ln0b0aaZXsoh_JHZQHK^5tyxZ82u;M$B8zeb4<C<K)vNC~m@l8%J5%}=qaGxM*b1p=exBs("
        b"yQ=ECG1gP-7caK%OJ6<j+I*6X|Ejm(-XA8b33VIm(_fwi&1l2Kfd_6p7B)7$9TH9k<qRg^DkDfY9;-2}<IxH`u{akIIXy(Jx@GxuQtxy"
        b"&$k6blD0yB;kz$56{Om#XUGB@Tr&79<U(`Q0CO?7Yo9+<{%{3$U>0dtO8NQl*F}eDu?i+j6w{H1g8`A$DcOCz){}TwwQ&mL`DJ<f@$m_"
        b"tr!Rw@`#1+I-$t`+anuY;I--6f4?2yF-<b9p&UYqt7z77su&|}MQ!RwrO%3V1V<@_qv)#@<(L0_LQd5CK&b1#d(R&X_s!i`%1dvR@rv#"
        b"@FhRP$V=&B59lRnPJ8R>kH>z)3h_YPv1{S^jX(p*%=Dc6E(iEo&R<eFx_8p_!BI&P#!ebnUKt&*;_dd%+VIrc==Co#~FjcT#er@I&o-U"
        b"*_kGrM+U$xqdPoQeu4j=IrBcyW~^NKpKuB`X+0m2pCqauop&Li|Vy`P8Yz%yEV?;(eBj-EpMH*N7!-nT#hv=Z#f_JrB}pl=7qf%Qu1kT"
        b"+*5X-S6mBbKcAC=;H;0!nb1C4`Jwlx*As^9Z{)&^p_#LvKad0QaZNu~95LSbtgxJK(~X0F0ZqpKB1(`=zd!B#VXN{O7#_hdwsY8{3mt@"
        b"^749GG%Fe;+|AAMIceT|FsQC)JrIkf4^802dx@!wHj^ci^K;E+HWm5L{(lchNCe!MAKu+zJ$s?3CXQB>vmn*69XK|;~3H9Kq8$nReo3&"
        b"v)+!0BeD$bE7i40n7enj|H$#oDwBgj*55|jfYLMGW@d1K#A-vv#`O41vQKyfc#sz@8pC^eX3it1UCp47#SOnvNF^t!psQ<x&IV}{1*x?"
        b"e8rxU<5%qtCXRUlr_%w3ZjO<;&r&2T!}==YuDE50TmTN0h#sl6S0WITbpe)Gz{%tPvIWzUoYv1G>j*d&cW}YYHan7Yp<IUQJfxiyD$sV"
        b"0m3HmI+f;#ht0l#^*^d;km@8XqK=e4OAH&1$i=>D0+s-Ap!T(V=&-$u{vZVR22!mSCO!wd4OEWj?ExT!b;Y@vbJF#YHdx!mdAG^=F7kQ"
        b"Iv&Nan*~yK)~ZKGY5kLT<KNLn*xT<L{Uta`d0Q6sHr!|$%&W+zwa3Tux#@%9keM7%WrAvr-Vq^)Sq)PUr8Pd9%}uO|v=<|mgbrKhW6jM"
        b"u9KMt4L?<=m%|%tiL$*Xk4DDuD;O?^rR<i5nEZ*Gy$di;W>Vxw&uzN?O!o%(_{r3TrNW5t@Q-u=$mf_SQkor!}0u=oRE1AYWmYsXwe+<"
        b"%fKantK8}I1dr;8=ek3Y+&wy{X!-?Vl(3i0;y;SaxXCodUI&41naJ5+(&fe~6D|JAQ?G`{)%*KZE~((rrh#1*G+{Xa{V{~KJotDMGz2I"
        b"|%S*LP*F|Lpv&xD7zz=>5}6Gp)h_8bdVOrXH*oh?m=`nz@=Pm34?;C@H{dnH{yZc}fw+vbHgtu9NaI>}jmJ&SK93nv67OuCMC1MjW#EI"
        b"4@Ao1$8B41s10eZqp{oX-M?Rm7_Zm!4+_LLu^Ynr?NXTX%|1~g8Plz#3;qs9$+F0L}cNXfnemD#U#q6-XGwdTgLGcs_#s9dJ&xX%(ae9"
        b"N*8-+-jh$4+K=1cjQ(ch^iB21ju$*1=vUwV3TymD1KIiW$bWX*+2{uN(ff^`<@3;`??C@?4gQDvFC|U8#a;h3T)KjB)Fa-N9scxxuQ&f"
        b"*^u6M*<*ylY|FaY|0naR(Y|295Z?~eRvYQF<i#N(9HfOm4oj`11MWmy`B)N|grKC!XI3^NkeJuN9DM}X=3L@Xpu2f<5A@XQZ+g(F)!}H"
        b"?&-hn5n4;){!Db@C8iZAZroEqbJ`^ztd^{%3xukH{2$(Qof`@d}dg)sn)VbGT7@G0stRw0GS<PwU~!nE70eUmt-*z8y(2ZD&L?OxUdWZ"
        b"HxjIX8FKNN4Berx!hqz<5)c(T|$h6}nC?Rm~rWAK!m!$nMTrDIN0}j<fprDy{_X*_L;o)r24Ge@ZB+{GsdTcy?}Pp7&@}pZ|9MdZ0BCU"
        b"=DZ6r5&<))=1YvtzynrW3euFk1Fc`d%<=vKhRT;A9Ji0?o^vsE?-?FpEva8Z50umyW?vqSL|=9UVLu+^t?FftZy&XMZBKa%vF8+lJgtr"
        b"R}<uEW!lH6Utmv8qZ426e@B{h`=9+eN4+co52gP{J9IYYA3xv!VB`W5I(}a-X;R>Yk@ZAKBSmO{Px+vp(&G{%)h}wg-3>T70%yM8$k;T"
        b"|n#HH($ah(o58Cv@xUHYg%&`?MbkMp)^D!I6`!OE-_UD*`wDUl?<x}O~bHdb1tz79Z34~&I{||qQ2>ty{^abv7@YnrR>#Z>TC+DGx0WA"
        b"N~@R?05gL5cJS!>DsP$rZmMc$nMg$(epZYB;Q1E%#Ai0t<C_{G=}(7HUl(XfJJ<Wz1XbiiZMBHZ}Vu;L}7;?W+q!Na~O2D_1+(fgsPu*"
        b"dW<!ownyS1G=cyO=wd^-<LaF3v?r*UM)q53Xo^<HWm#w=shKb4uoo;!w;E&dj4qkY&*6R(a;~&;kSjwq%rN;ea+-9K*aaym%WUm>pYzj"
        b"hD82P2udN;*m5@Lku34ldxJDhKVqCNI1J2k5Y^F=+SHSqoI9?JGq3&s)tteV?*aUH|64Gp;&eP?9O&w5-rL$miM4H1X!KuTj>SxlMdJ#"
        b"giTO35>;>~2RgNFFD+4%Tn$YK?oJt65j+QH+A`dl-DYw*4|$P=Nk0pGh+E$S#cC_8mp87EkNOxNbBcYRw)MmQM);LnSD6#`skJzPDzNn"
        b"b7!mp|`s91u!8Oa1`g!xW+^R>3GX3~ZZ4V;>-8h%P^N#898V*t0%U5ss*q-CXQA3ZQab0zExN_ouztBBmY;Yey*517Zgr^@sq|KkY=Ie"
        b"*SrhQlOn^p3UAAguQW0m|Y+DfbI{CoOb(a_$c^R>D3dnF|`<8Occ#O(X!TwGh&@p~XTW@`63GiBEC-5~6rREy#-vA_VTzZu#zh%7Auw?"
        b"Kvv8D*KE^w!4N;Td>V+FW^TTye~FTf@>wcKm#FDlDubJQP>NXs@Ryyv&Jsma;G^SnhjRiGB2-kk%orON@N+G?)MQ)%`{0*xJ`sy(-L|u"
        b"L?xePF}5g)%GMR>G?ft2rJK$jJJ!&m0#ZN`BOC@o<jH0s78zgCYq$sO@<|@&`ZX`C(JTE#ODz(4oJ9O1a#cumv88L4)^)X<yXXMWYeZ~"
        b"{isY)v8NsDzP{u!8$ad|a%Z-hk8P+*_wH+@=Avsf|5L*UF01s_Ng%ld|9#3E`|M6ti|f3<VD+>5eP>Sn2qzT)78_Z3Kv@DAUs)wg^g&B"
        b")nF`n%d(z%SEVE|8!CP@E2Pb2yT;9AH$R;7;EyqrEcx*+mB?rwtN;vV$kmQJT^J~|3Wv-?*G3*rch<AM$8H0Kw^-&)0xX<#^J|&r|v{7"
        b"$CZ4X1Q_}Dui4?-50pL?VG$0Xj}bD)Dh)44P&svTm8yXNY2!yw7Be!jjNJR)=zXGyh8L&HKzrn_e}JK&TVS?lqojd6=Py+O@bLWW7cwQ"
        b"&e+JIZn+AmRAL*rUF2wIK4qlfG%*InOIs94FZyJ%)xwt<a_~Cit)zm3KE}|IBhSNXSq2Ust3(S6%{&!FJ~CvTaB?*CC%_)vN;c`OaZ$p"
        b"!UXU$`*pfU3FU{rxuV?#ok^#lh$`<o`5$;-xaykJLW6~=NzB$zM-T?a=aAxHrwys9s5pm!Hxf5icK#iG=4vwLx0nIw6}g4F8($_`_VTZ"
        b"^9%2Xfe2$5t}GXlnD+W=p9pX!x_j1E$BEoYlB%|*m*D8Klc)OBbv);d@ZQ~lQR>m18dsr>znAwadHcGm;R;?vbz}CmDIJ2>NiT9QpEnk"
        b"NH&%&A{q|s;7R0{Mz5HI77&Y4d&C?vv6G++x@-NX9hj0H($8F%B{Sb)MCya#r^*3<(=Qj5JZ0J3}Fd-n5guY3mo=*`GO@6VLsypUQ5ys"
        b"7%eUcN;k(TyujElx^!7QhT()Sy0d!ZWo=np-dz!}_%fh>MFXnG_2asB(o5%p48cllq=OM@TTHpEX2%?sGq`z2ucckaJdfc`w(r7F&1WL"
        b"|vQuKzjvKkO|l8OZCueVe`q469YQL*krujeBu^tqaiNH@F9`(fu2(?a{FahrGQv&euIRV%vM9uYXG{<?miId%t&l2N|C$DLeKl-Wh%%%"
        b"?hq|vc83a`<DNbX)pit#L0XAkJ(1~P{zz(FNNf9wtu_P+ZButr?&ru{l`z6Iq8FcGfjeGWeL-t0XUD0#!&c(CJj>1ti@7G-B47EP=}+H"
        b"t(T}XcU$$Yeo^_xH2uc;?ZsWR?HDRN&h!Cs_C920DK`ERv|Z_KH|Ctj9E5)ulq6iGIaG~dvy6zdkHuBFzQZ85Bhhpn`u<V$_ftdCwa8D"
        b"fRQtn*cgu5+e;}P6<-G>16tR>h*(RGsHj9i(Hw6PbLi^Q}oV0}AGG1QnUONQeO=1*8MjvAH{M*-ty>GsUO*paqzruTw%H=bH|1;!G;}6"
        b"ik==Yoc{5RaVs|UsVXG3$z>FOtNsSorUvkd>^+yB=6*TLV5%cuLh$K3y$+fx7WB;(igwf`s6TLfTfRE$_ep$o}+LqA#~(2-E<#*L+^Hm"
        b"R2HMiM<ct-Gdn#-vPB<*MdwBU<*ngqqW{O7rrBQyt91$+;)F`OWbC^9mpS^_v1q4$~1(9Z!!Zagr6+O&8?{iLkf+?8OhS2DS=6+K;TPw"
        b"S=pVnW!;#+4J{GXcmCcAt_oo0_&xsJk3o|y@1x=BE%Vd$E77lV54ZGmF^!XJAq7RzR!4<erVbRiOWyhma+yvtjEp7{?r(=_4Y?|+L=aD"
        b"k^Qm#pqLRq^s_qLJsTF_pIf5;-tZ~(hn&hcseh9u{L-->F<kWfGMdc0Pz66ff<2tG{+bJP0i%nxt7G_;Zg$UF-8iAZUZYfT>U$l96U2P"
        b"mt3b6v-N5a07A0?yCW9$?))yz5Mptna54N4!DSv)Uo=Vz0eVJ<+0l62RzJX|W(mGgh{#kUTEb8dVYcwVCt^e8Z{O)=>ILCahi-ER(zR!"
        b"Fo2t|ZkM;_j*_yk}PIQr5w62q7gi)bh)dRa276Kb2N{ZcqnKc#6dbIu7IFiQD=%-~|FC+#hpef)WU1=%?0mP7Kk0GrC!S~=0Xx4_%YZ("
        b"KK}21tsbwEY!psdsIss;y_d;J9Itd$bW}4yMPJDB}-^!|aoU-0DJ$XRN+E=H~KCbR3e=B$c3+n`P6MQnS2;*$=gr&6rBIGB*{iHdgt7K"
        b"QNn>0X{X_<CG^AZO1`iFgyLsHy0aEgMi*UFqPZlRYQAD_`8_5=PN@ANAR={Vbu8uZ{rTynOk*HEc#(Bu_N^3qwl|a6Rl^%B8LxuOnvy6"
        b"(y*`#aCJN_LGSfw_#C3ouyK5(7LeHf6a3-2as2%|m2i=~a=JP3;oz;?^wW=HYYTm%Udq|WN#M=a{?9+aMqTE=|E+O;71ASyemeh!I`um"
        b"6{T}>x*2rI-meTH~f6o1Pney|mB^Q!^eAjSY4*pAUmo|(>{BLI0e}Np$*39}FxxwQTz1j(qLBQ4b8a;lY?^r{g?BhT-O(&<KqYc7)H3c"
        b">W#cws9vCSV2KZ@U#t^Wk4HmT61i(}`3@=unx2S2a;BKgr>GMd$l_<JU;Vqpz)aib}Ftl;c7zi0eoACUeq(&DQ88?rk-4s`j=d=7mZoB"
        b"rGCKW+a3(6G2a7IVZp3VKN^(34&Lw~IMWl-s}vklLhb$0Tx#x85FXH7*|#r)Bn<s_IP@Vq*KCWrKTUnqgL+6Y~AGJo*0GPVR9teEiHaz"
        b"`3X>m^HJm@xGirYjVfwYLcSxWN`P2eVN!a<}HWSzUrKNooxXYivSG#HdT#=<5Q4Lbiwo#uX&A(5-zD)W>zb>=E=%_(k-2<RcV^7;<zUU"
        b"G=*X-aT&JWW~^4Y=8F96@eHj^GT66~$s`z@n>FonU-5jrT^Gz+fqKRg;-tO*Z(U!(+*X=xd#5{`*om2$WM&y;mSmYElfWpG$Rx|M(3Xy"
        b"vC5zE0Ff&8qaMImLch7VWPhEIF<=H(`_uYE0-XAzsXVv%Zv)9>cueIIBrzPyI*w$-`sTyR~4m<<|41^}e1edq(_XBn*W`-c!wA$#B5eC"
        b"{(Z`oKEUvy3nZ^515HS_tIr~^j3{5Z5->^n8dKL}m#K_$@kPeoH#gTGhoq<K$_@6vx3l>Ss#xDegO{QL(cHTC*$1Ggt7V>jwYLk#OL1%"
        b"Cx<Q_5Nw1699#7y0HWcJl9E@owTv?4J>t`hfoe$g^BZms&&O%;82=Y^~Ep<YAk}l#T_KZhfPXz{l7Xm1~RRo6Ls!qvMJZ0B!Si%eM}fP"
        b"7sWO35fpsWzTTFpwnwTkZqq{Ex)QSpJ|>18G7^Hy&v-ITZA2HmuEZDo0gTgRb?OG^xT*}BQ-X<I`zBH?mhFxATU6i9;8pTN<=f#p*EvM"
        b"NUbx;#0;|)-#!dAxV?ha{#wr@SZ-tbI$*{7Bl?xYlD<9Qz^+)E$Yd2AWuV}lSEbAIyM&j$S(n#*$2u}yd0fvfiyM!91wy}H+R3ibT@XL"
        b"^w8U@3INyEXov6~P%Wn`l(VXCrF$}=K5*ubnI4QGH0%6IT$X%8Svp84IZnjoZx=o%ux5CB|RVB4}SMx`EjQh!Zc4dyQnp=R}JqTY(8S7"
        b"2FG(=oD)>MauHM6Ox^PQ`N=aFIK%YARxokuU;=+#AO*R`QhbJ=IDuitIc{R18e3Gqw)6UQ4bU7yPz1BhuMMnEqWHDFD~k@`k)8IE9{$?"
        b"%l84Nc`1qNFR+%UDg1Jv@MeA<bD<lCN8;k2~6D#(;uftyH|sZdtR%laG63#Ua->^Q^s~=$y~DBqD7Y`Dy(mlwyC~`_b<TCjYKT7r6U0H"
        b"!-Rz>}U3a(>EKapHlsoXx}@4_Krbl=Manr9)?e&O9WE@eWboLONhzVYG(LlA_5{gM~6*OC)sUcMtLrAzJZq-NyRy=5s6VM2~)q4w+cxk"
        b"IUB<#qXXu;mfbHb25CZIzKaE_SXXYu40y;*&nJSOgsp9MKVF(OKi%0?JR0}Ee~%mL+g>#712a+rM)upOx7ORlmfJJG244r8MIAmEZD^z"
        b"T^vvWHo`az6B_~BwgPUpZJnxO^_7BH(g3`ja=!>_h)B$;hBkD)@)=`Y%r=Q;x)B+z<TFU~zPDWnF;uVLh&es8d4$@~b^OLu~{H5lvzvo"
        b"9FKB4~f<VA4#!Ikpnw&vfKeC{Y)(N#aIl#d}StZvnu+1el*CzY*~_b}B&+cMA8xH<vBNH=>4b`2xfy|lqc8=ES&CM9_X4$p|TuXBBSF%"
        b"{UKNvkw8!w>VRVy_dlqdScqUh6-K+v|uCEWl3a@%po>f~nG$bWzAf!cb^?bTAYTkU4A$Nu^|Q6->KB-A$C+W}S>K-<pQdY?XO&>ocx{!"
        b"?~uG5v|2jStZ@aZX7kzt1lO>con1WVV!v|S8|b;bKHQr-h@oQc{{eq&(B`nHJuO5CyHMuoxDW!lyALDKo?}u#y@^qN=5=ZD`&>|8-3Vd"
        b"jVQdV7w8)6uJ0Ldz}*sja4CEOThdfE*H=860fMDZ@-VkFpORM89~&J5<tq79NEUjwB~C?7jp7sr;{${007dqcSzQqyf+TfDvQq*q1<wZ"
        b"LPoCE1BnUK>p|quClNII1iXgs7?vOpsUm1L0OuV1FcrQ#_BeYfdZ*2m@4!O)e!x&L)IX9(Dx~;>t%~Eb$URVi|&gr3@g)6pd{T%wq@^K"
        b"JN6w_e4ZP$yR&p7I}4+HIgFoQ9_Z-tXYFZZUtTPmqLt$qKCPs9BgZ$i~$|MvIHSLD*~YxXmQ#lJ37-<|xF^$%~6cJ{C7$bOKq`iGnUh4"
        b"`;OmI0$2ih@m6cFS2-lC4XovM`(79wN@pZMyyLFx0cV-W_Zuq0wPlkyKTTZO_bU_D(SkzLUI>+#JZVv1d!{9M3+^=h4shleCCyba~>{("
        b"%R;*p*JDxNaUKhoaV=$zdU%YD+{Y%zsVfx42@d=Lgq^|;IV!k7q9-gfzB$GHg=iF2pQ#n1{hm<GL8RFf-x8VTY~XjfN}hl%{Sh+qC5<l"
        b"js9nVaZcrK0v5FvT4X<(c;Byj>9<V$Ex<VUBJl$>wJPiZhH;l)Y*>F)IQfHvfEWLFdc|FKM|mu`yBXdS1Imhn1Q+94dSTJ=By3Q2NE-Q"
        b"BMNuCTlMoshMS<QWcs!^iP8Ws+^pB$b6Q7_W??22X)X`J8-&7UQX2YL9ev$O(o@6Wn-`P4dlJ~oBYm=pOQ({^5zvat0!=jFHMw@Pc%Bz"
        b"`Y->H;G?@Uj}{v}f$zmqBBnqxWe{)sFIh#MD!Ep7>x!|>UY@w2k%inNd*1qE4zd1f4dCYW+UsZn!*m27gV((fs%5N&?2lo-ZZ&K;}^@Q"
        b"-{#;#IAvrcxf>w@6zHI>WzNP1<HY&wH`+_)%@dkfiz^G5KzmL%SR1O#e2`8L6Vz6#!_|U5xHbrJxX+f<Y!mgy#^|4B>C{98Dzlw-u3Wl"
        b"E^l|ypzg7;MM>;?q6FXS$Ggx9IXSpS%Dr0wSKkyNl2HUH|`<-UV2Q^d}jZ*C6b^WCuNeojo5waQ}KY&**OYMs~O{QyU04edcif$>24&="
        b"FFFC$=0?*5yJtziRp}tE3!0TD$5oT8-sNqqVeQm@)FLDlRx4h;#88WveRsFncX(sFM%IWLMl$4?=nuv3r*_X*8U0zW54@%;g!N<XJCqn"
        b"4*C`v0kF7}0{_gv|3-=p9!6Gv4N;#Y4P}$ZvWSMha?ZX{exs(l;wCng#<9%sqnq`b`o^&rXzB-UJU(aYgAIx(Vm8Vr(H)B1EEmt22^!@"
        b"i@oxA#nytCK&+dR`J>`1}VcrWtu-Sn5en%wW_MXPVlF+UY1f8H5RF@EJQzrARf_%0Pi`*{~=Z>z59XwA#7s_jJO79=ItRSplKk%=iIgE"
        b"@ua5zvZhObac6kU9_+nO*e!1$_zz35|+RBjT~m{sA-8;;cuH`S5aHNVH#I9EjBa@CjoQ*96X#19SJjtuIr^o&^QRJa`(Lu4hhsbD!KN="
        b"xUtJC^0DKrT_LjM5)sObm2%%SYji+lF%@XsSwQM3TYz<2!PJf>heTW<%#^^`fN>SQo_95!K0RCsfXa=u=wQg4x2MnKj&6WX0Db-#4!e~"
        b"uzdfJ=Mqo*N{Y)*Ihzq{nJ9T-*bLrS9)L0<3!XiEw6*S)wxupSsCv9d-ZciWzA23QRyKnsVCY2b$PDTB%a3bd2*|^HC9SIwB4k#mC<>l"
        b"osHuCZ^3FX`t}hs!vkf*^^=LZ9CTbzuo<1+Lj%B!JI|j7X<`zj&eXk>yGZ~kuvn<3*o#X9`+yp$lrnnE8RX!0Cn%LGK2F|WcLWKhjl+s"
        b"Z|WB2WCFX<VpXWh9}#`c28+3>DAmr8LA2-g=}%$X2nODf`F$dG7k5IL=1r+rq$&5<TdR)&)1QGrmuD9qDTC*I+DkeDkAE1V@(>HVp#%m"
        b"Dks!^kJ-y8FJAfh2Eu-t)C@<kbX2!J|3G;)};^HctdFI<K9b>l#~K=4rV4Zk@rs#9ukwSNDulI3D9c<I&zC@cNaimpswL_F|83OmB8yE"
        b"(j{Wd{64bDVs5q6(?1`x2zw`*I#!UzH<rxlt=uvCBGl7s6M5>L#+J>xhk;y@$)t__s_pL%SB1Z&YGNmC;S7STrbale^&U@I?y?c9)Z&^"
        b"g!<_+071tR%LS#GT7E;u3`B?{X|i-Baj_K+Q6nSUKHo)7k9Vpo#W}$tdT<jn#^X+KbyIAhP;YLPL6WF?wh+|J@+%J8+K%?E_Kf;l(>iu"
        b"|#-T;&+EW<&!9!(WQr_la_`z;<QPkAR*z=YnODbR_V8k;cbo8o0R4<&?cdiV>P5W-}ykMEu0oy|i6<;5e=#~J`?i94W=*lygmi}_FRQq"
        b"v<e|Q;9tt)Ix{gB}uScuuyM18t=#rx4*_P*dKWwJIfHnR2Wmg_uI9b|du`-~6xY3@eyYjXaV@`#$?<0li?&9fJAC?_C*-8NN1IvPGQUm"
        b"~g}%wY7Tiy2~sp^V7DE@kS#o3X}nNy9?=au$h++ln(CLsmAjgQYQz+wo*pm+K@1w3=hC*f~lFx|TIPTR#nrrm(wTYW<w<-L%}qV#`@&*"
        b"wxd+K>6F|2e16sXh2lQ=n$s|s(JUYXz%>?wsn&mdnipz$Y?XGw?e{Ti^p0jbESQG20f=rCK^Yk<Qw}_=aUy)a&C3Ogb9@viC=U^Bt<E7"
        b"vu1ChuLd-^)EXWgFyIlcy=ZV)l!1x3qUE{t+U*@}O!+#sjr2Td=E+vr?%-p04nkmmns9K4)jTRA`qS^<%Lb6#@jle-M8C3TZn9N{ueBB"
        b"P)C1JIHal41DbnyWtq$nmR7txxBWqXdbOSzEX&h}Rwj+Db67Ndat?ir&%Jx@t;M2n)!JP?bF=lz_`ohV<_B`l1w><H@Uby1-Y$PZQ&3Q"
        b"Q{qepKXE}Hy%FOKuBlJt<R@Yk<^{=R1FWG}vHg3p`k8EBjv2UO~ATFYR=ta3~vuvn2@(-jJ?c?hAkjiQ80%McvBQf}fb+I1`S!>yEZk#"
        b"DUETQFmkEwCM{-ud;iHu4C(TD+CNol$6TVWbR?JKf3J&?jzY?vP6JY6z0{1X$7DE+`(&%t`_<Bs7K0A<m9+v7PKWrAj?Uz;!4zJeJ+&7"
        b"$1RmY1`%XPAi}3^?4?SVXkh3MJHQxw*h;M-F;~J<j{h7b-iI;+Ou;25wzBw&77X+Q_BhlHx^e+hx+Zt3du$9iLkaXkB$PBroXy=IkkDT"
        b"G?0;-c4??=S~dcPHo*WDST(i_^@CG&CbwvX)-kjXod<i&2h-x=y-wKma*6lQQmlKKdCLLdSLof+j~Po@{3G8h>!%rMJ)!JU8~1^S*~yO"
        b"m@%UzKG5)hHeX{(g_l!9i;v$FmRTF{@-cERZ^6Pgo>-dGALnrL-TEBpDXa9H(Nn`@!6FptsW4OuQhI#}X+t^nM=9P?6=lHPVvL;MAD5D"
        b">^3yUd-re!v3VxraPSOK1^C97zKsacSyy1160z~D}yeL!d9C`l;=j_k<zifL<YKnU{b6H&+fGtZ#c?NqQ=lOrrS3Hihqm7zX*&B|kx-@"
        b"g8!UF-tJnrB<am2(rlNNyibHEB^)p*a23YQB|fUY3ux*5EZZfW1PQS~3-`_sHzE+O~mJ0l8>{)lFMmGwx<M-03=LQ{CoZal4SzwU_BzU"
        b"{+4=7~(w6_^rdn*!hHgiD;;T2!`Uk+gV4h4*CJ3AVi-SdfWgCju8XXG_hoWE;U=GM1xkDN$By;3{mkmpWE0fZ#z5?4EHlolWX?&)uVl+"
        b"LGkjs4;W$A)=aD)w{+~SI9^@p>y*{KA3qTItm2c6qUM|3&dc#-C$#F*`*{_(r||0+VmdG5^fh~P=b{Py8CIFO^bX`2i!J%FK=(tO`u_+"
        b"19rpa+z`w;F_$T-=(JFK-o=a9M1^<n`<_`P;3r9gp5f)@eT5qA(nt#LI_N3$4;If>(lpJBY!(F6%u~HejO0Tgm-eTYGzQ4KgU<erR?rE"
        b"4Co9OCooaK#9s`_wEe6CuFpi->${n%!W0<du`Q!8XRz8s^q%gtpig4Ja<ga+Fnl{yAYI`@(cEktgvvnq0PrlET!#5||RxR^b^B^_Mr6s"
        b"1(6_L;l+$*FX39pNa;>sr`0r1|ucgQT4yaZGeo2QWflF^3rnIg#BVn^AJCwxM=Xr_^Fs(LG)$7u_~kM>b0wZXZlNy|<5<Z3Wj3z)h6Z;"
        b"x(su_druZ!=7K%*P!M=8AbTg6=V9&dgh^PRFrmhsm+=~;9{$9UKb+Ec+oM-sr}n=hNF$_)2jvHSk$XGI%<4D1JE(t-bou7YC}&=69##$"
        b"wU|08eU4u<ASXgm*y>qeQl@~-%;QN#$SST>DZs&X`Uys%rN5XgQE54bN?}VueV5rf&ID&V`Y0N)QEg(|MES`T%?SILv%4gNl@-(LN*aw"
        b"$$xDYcMFsaHmNsO^21TX@hQ<YeZa=sq=otb7juF?>nM8>Qi_o*A)8(XjLxT_pamm<5Cs{{Z$ZM?V5_ogv`L_kn<DmGoQ<Y6AsY3<bW<~"
        b"PSHo#3=b8p#4s|I%>3zM3uny82l%Q8sWvp##k-;G|~91FMY2Min*y{J|vPPPZ8x4?2@%8q%xKnrKAw{M(_tWwOPs{1FDdG^-18kHPBne"
        b"V8yC9T!ws@r%4&H-xjy3ZP(lXz68DRi~-Q#QPVQ-=}936`RTFsL?lv*P*71E3>2@`UCY3cY^uD!w>vv3U!oi}F8(n6Dmv=oAFp>}UB6P"
        b"rrZc4*A#v+KvXFEj7u2hVi?k)rqdgyQI~ojJ`?S*j;o_^BlZCc9e?cL9#$Cam6vS6j(4`!OiARVJhO&qC=2HK}zzo0VpRY0jLZ$M#<5s"
        b"G*uwVukfjf#2&1BAWO^*i>wL|_^VwhPZm0-4d&K@hxb`T>0<3rQh44s&KJ-15s!Uz9Jz~0A$7AvqYPq?m@U-IjA03wMoF)hqZXK(8tCI"
        b"_opc0Y=~Hn{K(ljtqN1{M-dZm+Du-SDj@cGIWT}caY14NUEac1KhC;ide0gYb4$nhY=dFOIs72}Ru(GtljNE}5RB>u%TPYN<j=-g8$qZ"
        b"r5R*JDOWc5s}eO*pO_{vT)94vFg22N3aN-8<deB+JXbT&fH*y&x$EYn-^>!Y|Iz#j3|d4;PfJ2>VYr&|>d`Xah9Qoav4r2lfU{XVC1!J"
        b"QD)T>SM}G*=zk^Q-W?SJP>KFbw;R9$bFt%-#7hvFfh?fjz?PWT_Ox93`WJC|A$eoeu8pg_GG_8aRD@ZDV$@4Gkk(rM`ttjP`i?=wz;Jp"
        b"cQKIZb=poDW}*{-7DJ58(uv=yUv3$ACzpLiI=W%uSc`yrw|`MeB!%n6Z*mXCdhet{0=hlD)Y^<s4J)8^ZPM9H7>W}mPzAE8@myA;T=8X"
        b"-|_`0vEbe;NE~A{rUe8KW)}C|Eq{$g2eFVaVcIjSsHi_7C$uuqZ#;_q6h*>_wW(0egT%00yw1O{DuDRpAt!R;z69NBPpNav&xG5)NqV0"
        b"5s9?ZZO%ObO@$Ee+mmZ<EcDCu=lfSD4NEkGWNbbZk*#wFd*TLXOWKh`Xhyh;L)h?Fnxid!B*l>MqciX&4A#yIv(!s?ZM9uh6Ns-R%SX2"
        b"soTHW5c>4wefiNVssCA&rITU80NGJ8>58$4P;Sykh1^5j62EqggbV_jJTqSfo$DM`q_DgI8(UU?4C-9+wbrc^RoMyq<6`J!s%7^|Y7Pn"
        b"?&0%km3R;}T(iN|HW8S5(W9=C-CzI1TvlNLQkxxGqh`ePL{in$&t0a-I(agn2<=x7?Hv4V}F$<n4h}-<HNd`_YrZ^w5|R^R{AhDQFeeH"
        b"MbVu_|zu2*D<vNA?-iB4-B;r(>rEHM4i(NsF)y}N5g0mrcO^3lsMrSX{mwbn9{mPz+k-xTb6y-M!D@d15}Nd+=eLUo3?O^^4yeUA7^#b"
        b"hELt5OsZQUOXh~Wx-|uFKe8(+Eoz4wv9i%`-8&eKMop;lD{31-;Q`?8xtPSjqZfU^P{&~V)Bv?@4mydSZROP|!Kw*vzoHgZTw<~EIpcC"
        b"rdX2iT2x-npTUlnyY-2H|!s_VQ-qe;QO;o0oW!zX@9}QY8um`791p+<Ik#TEUiGdlgu$eUs+okM1b^DU@pV1;JL!LOg1uu4*;vehoAMS"
        b"4*c^=&J69TQ%^g(f(WN3ya9cGw}we6z1DH+o|vSL{75JKe^*1#$iOjz31Z{cB`0;{6L&EA<LE^eOmXU`wQOKl#s64=c`adJ*K7Dz`Eeb"
        b"+i~vi&NhY_A@v%00s*@wqQkYt|24m*n2@#7JL@*0EpyChs*OB1(N;odygF+FFO&YpR9ww2s>0X;HpDZ@I3jlU^V;j3lotCFMd3chNH`M"
        b"oH!B4k2PMJh2D`%Sm0tFih^tNa@8su>!gMBJAq<K*C*8pvRoeJisnY$$)_O@2<~VNO=Fy#}E*BEBeEucwK#<_mFDgvtHt|p19;+et7#4"
        b"7#^CTkBAu}!n8!soEH*1Xa;GgOXp+>21!Qr?Slp!Uag1S4hI%ZWQ-3lx4WtJZQGhH4u7c}wpM1|!S+*D5enO8>*T?{8Up3!tS{&Cb}ff"
        b"_rF|<K4Y*OI6}49}QFp95noY?snM>_W8_RA)R*rYo7JvaXgU~4%nW-P9i#v>P>9lC5+yHA|Dl-Xb`a#)ZF0{05c_T+KZ)Q#{46K*b$rD"
        b"-Gt(&?P;J}qcq$aFc@ZhZdS~eyuS)nDxJ5l_t@I&9~<k?=RwI7>V9C6Btb7*S3WS;-?-4JEU(Kd48{KV~dh0BQTL%aaUYzj%i;>ejwTQ"
        b"^Z<msuHIUIN$A?6at)IL}N|%l_Jk^PqCp?5>hv8}~Hy>WYiQ_2E^M>oRwDPJB0~9zBO>r;o1kUuSQu>==jMB%UpdC5d>5a&*E?7Og;ce"
        b"VqJub9wtie2?LDFzn;vc$x53czq@x*%^8_HDTgN;s$aTOVU_opmaA$*`?*iO#RAeb590DW?JTCt(L^KRE!~ZV|&f=?42cdIyZi=9$bms"
        b"&KVC5vGjQ^V$Kx_`?H|M&`Wq#?inhvc%pwR$otICdhjOfZM5<V<DZtdP@OdQ?lr76{FE?x=))I1zqUPn2sCgMquuf@Zt0k^k%F-GSbN8"
        b"t%2f8*l8p7W=Dzy!35Pn<vT?VL;X7@Cob+coCpR_lxU(1#?>M*uhb+#1i;sWf-EvXSL$p{}^t+(fY5d9@)X}qqF9SuP+do{87d-E${4l"
        b"z}sNApLS3OOHvTssb!+-~emxI6l%VgnydMu2An`7bQ{hTZi1p8Ys-^3`4i_eay{N}PC$H<B%pCM<V3O4z+_D2~90#p4=l~2)yX6oDn6i"
        b"Zo`7)A<+%=Le=YDpQCRz1A$F6dlgPVrj5QF+3Xo=aZTS|8^vM-U&~ORnAndXb|&EtG0zGr6jpkyqJ7nyJYZbOHHE74)1&B43$^OICzuL"
        b"#BBR2?YeX2^$fnN-<`Y$Im^d$q=C<=0d{@%z}SpT;^;@s;f*o^=MIF?>B6520Si$i1x%r1!qW}aZBgjRCSue``}v?d}*lm$!g%eZ>+@|"
        b"(Vc*pHa%bxNv7z7Mzc`5Izt`8TMX_MnV@yIzwMS)411QXdgR`Yybm~UXV#2Nw0QTIwrg$k7iZPIiVptkI#%<6Z;Mbgez|yBW!JqazUfh"
        b"R7D9O+(+{t}?9G#=waSIJuZUwA4v@Cs(}&nhRW}ShmlpSZ$@S4OFl3|4q%*_o4EwZIF6mG>HkfOtmJx9$4es1jp7~fOgXXtr5utv|HFd"
        b"6n4S0{s-o0U)Fr{A*!gk{JMft*e^%0)xdHuDG^FxU-Got|u`So%~@L`bz1!w)JIlM{lcehS{U;IY{x9*qNxW=Li(ACFXTsH92QsLhK1x"
        b"ux5JJky=`J!fLYn$ZY$d-1s<g3fg3p<nBwI^M^rksEJsAFt==*HP*U+y<G5<jm<M$g{QH1z!b=lS)Ynh{uQ{j0g}4hUs`C|xao*E@EK`"
        b"B6;&Ys+6s;QF;cgCRHH!z_m*zwk0M(0_Bk{n~ee%=**#bg?KMS^*4?Fj!2&kX*^0QK)1b2i;~T4t92^txoCMx{o_e8bG(ZEE`^pr2gpm"
        b"aFzzcz{zd+P0xZEadH6FieJ9EE}NSwFD(L>6k}Vr8r-Lgl)C+X)6JC*A}Y-IkoghxKAlHR%W6#BTgBC)w$Cn&6-%Q9eXrjM=VJjh98+J"
        b"4C>z0Ml$SIRGI6of>5wd9V;r3Z?urQ(WCInTc+yN$2wxb~{VZBroRgrdWQ3A6qO@ke`KN(BiMbEL98pDfCag;APjPmt^{FinT~Ct2?+4"
        b"@!KktQlzNs#ZbU*5luxtkJC{p$9LJDu_@x3Wu-HYFC_W={*d?6s{nH2HH4CY>w(IVFS=G-1{AGLYZy4JEfFF8KyJ~`~4ouVMuyKF0`2R"
        b"iAS*VS)t@LXCGYU8X3N8YzD*SveBZTuqp;p_Ls1Dxse*3H_C_t?Fv^p}n$QbXpC;O{i@KmJ<zr@>#c*cTt@bz5z_Kb2gAFbH56);aP|&"
        b"u9!`I-?B1%f!-&V1De~?vr{37e@j#!KxTYc4It4&}AcsXhGH-``zMGQ*@}1snm5-R{b0+cmK^Q!z@qTfe)Jf=S5L0r=kb?aCFm?)Ui>N"
        b"7rtEeJoU-_EptH2qi-VX^saAv<>LK9@80_VEy^rQ&nO0sH^KVHFcX<+{}N@+Lh+MXaong>G-NL5PL|nHC+EadBeMrW0(dDEoll>UpA;z"
        b"ANW*WkOk)mz$}jn`Y*1NwzvE7p$yzd@q>DAn3yERRfpFEzqg;R5P?FyK?ZYbImRe9aqug!<yK#0*Deti~vF22j=5ed6xp$?iLd~-=mrW"
        b"C^1^J{FX?5Rbp2l9tcW*2a8Ivi-Eo^RTat*Rb((lk7c!0F+^`u3@ek2uhI1^#0Z77aHIla0akQjd|I0}y*S=&ntm|8%eoq!Q9=yf^i5P"
        b"d7aMw5sNPA7&%Aj_3Z>j<|)Mqya$ZK`4SY&%?Po>{ezdelQZ*z!4;sZD}g@zTp2+q+|$!4qT7GOr6N-fAuN<?c-%JF`y_<Jy6%CBtU7D"
        b"6yoDf0VGl){unCI-|KRA=k<Ax`_(>;)eb(??xEba{x4+uU`P2bt4_<+cu}2fT^Jk(fPzSEOe@xHwerqT1l{?IV!G7E*Mb48HIWjc~&;5"
        b"63$n48SwQ5OlvWck}2itCe%ieCEteVujpohGn|qZZ8B%nY#L9}*u^o9ygpZYLr)2W9i5f95Y;@E5*Zu>%Iz%;OlU06js=(m8H>n}v&~q"
        b"NRAJ%ZW=tz&NuyQSwaQ&?GB#|{DPmityF%5y-8{RrS!Fny9`)GscSP#Ef|ik<<LZsM#lwq2J<Yr87#mJGN!B2Rn3~?y^~-}I-op8wFX`"
        b"p{X>OWxYUpY_Qd=8=MhS{v?e|3?*3S4K*EK+#!D2`ZTmwSf#cY(2OG`}kP2EyfnaE55XBg90o6BYJ9=0VDH0oX{jy1$UT6VMK)?SV$dK"
        b"ng%Hny`DTohEH&qmtf72fmhK5pQCR0wn_^=$m&PH+CyXD>v}haM<TU-uKX0xoCKeorEWb&EGCZxZizMF83WN;o|=*easW3x=p|V*QNH1"
        b"q`?2Ck>JXhEv;L>*J4f7#F1zb!$jRpO>lG1@j0kOQ!WsXtB(*XCLn^*<sbFkJB@nmpA4z&BUyIShXDOF5R}B^o$*`RoO*xv70OB2Tk#o"
        b"*{V|#yevVnwF<%%<{Vltx`CeF=Fz^Eu_`ulyt<!LP$|o=K}~QA@$wXDa&4Yzwy1Sdkvd>BCq+gS*Uc&0(x^*@T+8BMRQPft_yq{6THpm"
        b"ptnJZL>uW3eoT2A|-C-N)B`mcq#s}j!Jzh<CA`WtO&?+dKd%I7EANkK`?}svXy!Y<Mi;kU;|6`sioWUYQ#Ig*11FoDQE)iss4D+#z>5x"
        b"WARu|J4M_yV0SHuKoH*H8w@!dKQYdM6nzUj)TEDlO&Hb0A&tsI8-u(z~neg~s#M|T#gPXk+EtIkeK(e?v*l>Y_Ldpyk1q&`gAKhF!NT~"
        b"_<X+|PG_nf74`qho|FWf}?M&S@FT1T_$sL}-}YOdDb^FX~By8^RKd1+G}(Ol_9lcDrr!<O6|qwO+ZEjV){C9<I5l_?&$mrOth3+XhsK@"
        b"*`9VE;)DBS9`wa?4LYM)p~YD?Z@D&BsCv-0m+MOsF~aKMn!a`oj8Drp7CyAj5j$t$Jfqx33Sw^Sq;UdUlcCjdK=YKTxTVDX}!;|xgl!6"
        b"R;V0RoHbhWa{m_T(3pQ*aMXf;h%t7hFOPk&y)unIAzr2-P1jec<@GjiZnZ*!-e+B;?3@m)qUeOE!k5vn%{87fYtEa!NVxp%d9oC+)8#V"
        b"8hRrdfkTR#&t((p>iIPQI+d3V#oV(r)iAPlI6W`Ru_S^U7!G*5`k-FoU^9FtC{m{8X{qp00X_46eM~qPO`Uw6*{YUPV2lmr0;@3&M@lS"
        b"1}B`~%GTKe}J!S`i{4WG2dKVSb+?w<YgUeVtSkcoe^_AleeKm!R^O8(7UraOaD!YFUftnW#W9R)M*Mt8#AyD$dU-RhMnUVsegiw@FiU}"
        b"?|TISJzNN_8l<2&MB2?2mfta3(@?Q|%AJBt%XXX5N3Iwb1o2!1e?m=}o#HPRR2-uS==+p}&#pAI)&v778ZacYhkztblEVE|G2wPg}&+8"
        b"9Um%z9u@S4Q+Nhd?xsr@O0|pL&xA2%xgTUm%Voi-W7jrzoh;Q9gu^!J;z0cw?6?tmbgAK(tcm3Xah}N{k0H(<bJcG|5}=w&ipg~FSQHG"
        b"f<Jt2jgC5e{kMtLFDcg<{e(Zw|0gS^Y&R0~@4Wv&-1Yh0T@-GqvJuf^8&!>!HTBNgZ=3x3=JIj1qc78%KDQAIUOR=fWKB5xHSo>27#`^"
        b"CB-mGstH?&izjbX*;<X{?$FOK@5I^nBySrlJEkcEEFI-T+u*n0jb$;(Lfl)_Kp+BSoxrtw^9)!s+cUnCp|3cP>MF2h0Ib2Wc7=llgz~-"
        b"p!gW%cHbZBwLq?Fq>0FuNM#mef+I1_2D_<3<=v|d-38XUx~9T&w#q58EBXJD2+r67_eG(4*bc{-*Eh)4F>%2(Y_l3fwm`GS=fYGyUY&-"
        b"&p0=wo9jqGh=^0kVE?!y{kIS@@l)VtaE3Xy7Wwx=Uvp$CaZ!2uoAhM6YTtqr`gq@_p{fOtmeY7Yp{ZK>D+~R^ik*yXL?f1LEU?_bZB#*"
        b"@yV}DMyG8M$x{!efOiZ>&hGe^(>)i;8iGjZ;j^kI}U_mbWypVsuDlmJiVnhoGZZt(x89g=k=3a*Xw|!JisIDoE|oI7)-}r`iRI4N5g#P"
        b"6ESAy=q;hXwB)wuUX{FqBCw1%WyBv3!5Qmk*7xbspH>>mabKCQGeM-koNs*4AJ}4ljwzNw8vmNrwftrN&vDTgA8*L4&ENlLn*DG4!FK^"
        b"AazRo2e|76VUH;)uKP-g=Zv98p-zhXUFgrTeHOAA-cXRdpp7E7MomS0RUTQR~0=<;|g^3+i)7~!IZ9J$Hko%gqU%DnQvC8YJs|wGd3CD"
        b"Ux66WW%^lxE4UsOA(pFVt49C;fGZp^vg5t*VSB)SH_d7cdUePIs5@&4zj<LuYIpX7-@exFiqsr^GIick~|G~6=0j9Y?tCy)WhHp9ESda"
        b"`h!xEM%rFr@|7iye)R&Q1#nx|7I^v5<XGOhRZ>Aj$7(PAZ%Ept5kB6Bf|#pZFvajjAI)yq}xG5KnwlRUqPOf78j_i+Ci#ced6Nba}t~b"
        b"|zWl5ZdRf^Z#vfR_&D9+B$0fH!{iy9s"
    )
)


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def points(word):
    if word == "_":
        return frozenset()
    require(len(word) % 2 == 0, "invalid coordinate list")
    return frozenset((ord(x) - 77, ord(y) - 77) for x, y in zip(word[::2], word[1::2]))


def neighbors(a):
    return frozenset(
        (x + dx, y + dy) for x, y in a for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1))
    )


def connected(a):
    if not a:
        return False
    reached = {min(a)}
    while extra := (neighbors(reached) & a) - reached:
        reached.update(extra)
    return reached == a


def move(p, t):
    a, b, swap, dx, dy = t
    x, y = p
    if swap:
        x, y = y, x
    return (a * x + dx, b * y + dy)


def fit(core, forbidden, label, patterns):
    target, walls = patterns[label]
    for a, b, swap in product([-1, 1], [-1, 1], [0, 1]):
        x, y = min(move(p, (a, b, swap, 0, 0)) for p in core)
        u, v = min(target)
        transform = a, b, swap, u - x, v - y
        if frozenset(move(p, transform) for p in core) != target:
            continue
        blocked = frozenset(move(p, transform) for p in forbidden)
        if blocked >= walls:
            return (label, transform, blocked - walls)
    raise ArithmeticError("unproved child pattern")


def derive(row, patterns, i):
    tokens = iter(row)
    terms = []

    def visit(o, h, s, required):
        tag = next(tokens)
        code, detail = tag[0], tag[1:]
        if code == "?":
            (p,) = points(detail)
            require(p not in o | h, "split on a fixed site")
            visit(o, h | {p}, s, required)
            visit(o | {p}, h, s, required | {p})
        elif code == "-":
            peel = points(detail)
            require(peel < o and connected(o - peel), "invalid peel")
            require(neighbors(o) - (o | h) <= neighbors(o - peel), "detached boundary")
            visit(o - peel, h | peel, s + len(peel), required)
        elif code == ".":
            require(connected(o) and neighbors(o) <= o | h, "open terminal")
            terms.append((s + len(o), required, ()))
        elif code == "=":
            terms.append((s, required, (fit(o, h, int(detail), patterns),)))
        elif code == "*":
            partition, assignment, names = detail.split("/")
            labels = tuple(map(int, names.split(",")))
            boundaries = sorted(neighbors(o) - (o | h))
            require(
                2 <= len(labels) <= 3 and len(partition) == len(o), "bad group sizes"
            )
            require(len(assignment) == len(boundaries), "incomplete assignment")
            groups = [
                frozenset(p for p, t in zip(sorted(o), partition) if int(t) == j)
                for j in range(len(labels) + 1)
            ]
            require(
                frozenset().union(*groups) == o and all(map(connected, groups[1:])),
                "invalid groups",
            )
            owner = dict(zip(boundaries, map(int, assignment)))
            for p, j in owner.items():
                require(
                    0 <= j < len(labels) and p in neighbors(groups[j + 1]),
                    "bad incidence",
                )
            children = []
            for j, (g, label) in enumerate(zip(groups[1:], labels)):
                absent = h | (o - g) | {p for p, v in owner.items() if v != j}
                children.append(fit(g, absent, label, patterns))
            terms.append((s + len(groups[0]), required, tuple(children)))
        else:
            raise ValueError("unknown pattern token")

    visit(*patterns[i], 0, frozenset())
    require(next(tokens, None) is None, "trailing tokens")
    return terms


def parse():
    rows = [s.split() for s in SEEDS.strip().splitlines()]
    patterns = [(points(r[0]), points(r[1])) for r in rows]
    require(
        len(patterns) == 1186
        and all(connected(o) and o.isdisjoint(h) for o, h in patterns),
        "bad seed table",
    )
    require(
        patterns[0] == ({(0, 0)}, {(-1, -1), (-1, 0), (-1, 1), (0, -1)}), "bad anchor"
    )
    rules = [derive(row[2:], patterns, i) for i, row in enumerate(rows)]
    require(sum(map(len, rules)) == 10539, "incomplete derivations")
    dependencies = [
        {kids[0][0] for s, _, kids in row if s == 0 and len(kids) == 1} for row in rules
    ]
    done = set()
    while len(done) < len(patterns):
        more = {k for k, dep in enumerate(dependencies) if dep <= done} - done
        require(more, "same-size dependency cycle")
        done.update(more)
    return patterns, rules


@cache
def ball(o, r):
    if r == 0:
        return o
    subset = ball(o, r - 1)
    return subset | neighbors(subset)


def transformed(points, t):
    return frozenset(move(p, t) for p in points)


def inverse(t):
    a, b, swap, x, y = t
    return (b, a, swap, -b * y, -a * x) if swap else (a, b, swap, -a * x, -b * y)


def compose(t, u):
    a, b, swap, _, _ = t
    c, d, flip, _, _ = u
    if flip:
        a, b = b, a
    return a * c, b * d, swap ^ flip, *move(move((0, 0), t), u)


def simplify(patterns, rules):
    free = [neighbors(o) - (o | h) for o, h in patterns]

    def reduce_child(m, t, b):
        o, _ = patterns[m]
        require(o.isdisjoint(b), "forbidden core")
        if not free[m]:
            return len(o), []
        if len(rules[m]) == 1:
            s, r, k = rules[m][0]
            if len(k) == 1 and not r:
                ((d, u, f),) = k
                shift, targets = reduce_child(
                    d, compose(t, u), f | (transformed(b, u) - patterns[d][1])
                )
                return s + shift, targets
        return 0, [(m, t, b)]

    simplified = []
    for row in rules:
        result = []
        for s, r, k in row:
            children = []
            for child in k:
                extra, targets = reduce_child(*child)
                s += extra
                children.extend(targets)
            result.append((s, r, tuple(children)))
        simplified.append(result)
    return simplified


def blocked_path(start, target, forbidden):
    if target in forbidden:
        return True
    area = start | forbidden | {target}
    left = min(x for x, y in area) - 1
    right = max(x for x, y in area) + 1
    low = min(y for x, y in area) - 1
    high = max(y for x, y in area) + 1
    queue = list(start)
    seen = set(start) | forbidden
    for x, y in queue:
        if (x, y) == target:
            return False
        for p in ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)):
            if p not in seen and left <= p[0] <= right and low <= p[1] <= high:
                queue.append(p)
                seen.add(p)
    return True


def conflicts(x, y, p, q):
    if abs(p[0] - q[0]) + abs(p[1] - q[1]) <= 1:
        return True
    ox, hx = x
    oy, hy = y
    nox = ({q} | neighbors({q})) - ox
    noy = ({p} | neighbors({p})) - oy - neighbors(oy)
    return blocked_path(ox, p, hx | nox) or blocked_path(oy, q, hy | noy)


def validate_contacts(patterns, rules):
    chosen = {}
    count = 0
    for line in CONTACTS.strip().splitlines():
        label, index, lead, style, *words = line.split()
        i, j, a = map(int, (label, index, lead))
        require(0 <= i < len(rules) and 0 <= j < len(rules[i]), "missing cut")
        _, _, kids = rules[i][j]
        require(
            2 <= len(kids) <= 3 and 0 <= a < len(kids) and 1 <= len(words) <= 12,
            "contact arity",
        )
        order = [a] + [h for h in range(len(kids)) if h != a]
        ordered = [kids[k] for k in order]
        decoded = []
        for word in words:
            test = tuple(map(points, word.split("/")))
            require(len(test) == len(kids), "contact group missing")
            views = []
            for pos, ((m, t, b), sites) in enumerate(zip(ordered, test)):
                o, h = patterns[m]
                require(not sites & (o | h | b), "contact on a fixed site")
                require(pos == 0 or not sites & neighbors(o), "reserved rival site")
                inv = inverse(t)
                views.append(
                    (
                        (transformed(o, inv), transformed(h | b, inv)),
                        transformed(sites, inv),
                    )
                )
            x, first = views[0]
            require(first and any(s for _, s in views[1:]), "empty conflict")
            for y, second in views[1:]:
                for p in first:
                    for q in second:
                        require(conflicts(x, y, p, q), "unproved incompatibility")
                        count += 1
            decoded.append(test)
        require((i, j) not in chosen, "duplicate choice")
        chosen[i, j] = (ordered, decoded, int(style))
    print(
        "cuts with contact restrictions",
        len(chosen),
        "pairs checked",
        count,
        flush=True,
    )
    return chosen


RATE = Fraction("4.2")
PROPOSAL = 4.255
RADIUS = 9
KEEP = 85
STEPS = 10
ADD = 149000
LOSS = 4.0e-8


def frontier(mask):
    out = []
    while mask:
        j = mask.bit_length() - 1
        out.append(j)
        mask ^= 1 << j
    return out


DEPTH = 10
BASELINE = 0.0005
REWARDS = tuple(0.5**d for d in range(1, DEPTH + 1))


def geometry(o, h, ordered):
    # Make room for the entire search ball to avoid wrap-around on a shift.
    area = o | h | set(ordered)
    x0 = min(min(x for x, y in area), min(x for x, y in o) - DEPTH)
    y0 = min(min(y for x, y in area), min(y for x, y in o) - DEPTH)
    stride = max(max(y for x, y in area), max(y for x, y in o) + DEPTH) - y0 + 1

    def mark(p):
        return 1 << ((p[0] - x0) * stride + p[1] - y0)

    bits = {p: 1 << j for j, p in enumerate(ordered)}

    def mask(pts):
        return sum(bits.get(p, 0) for p in pts)

    direct = mask(neighbors(o))
    step = tuple(mask(neighbors({p})) for p in ordered)
    return (
        stride,
        sum(map(mark, o)),
        sum(map(mark, h)),
        tuple(map(mark, ordered)),
        direct,
        step,
    )


def potential(info, old, extra):
    stride, front, blocked, sites, _, _ = info
    while old:
        j = old.bit_length() - 1
        blocked |= sites[j]
        old ^= 1 << j
    goal = 0
    while extra:
        j = extra.bit_length() - 1
        goal |= sites[j]
        extra ^= 1 << j
    score = BASELINE
    reached = front | blocked
    for price in REWARDS:
        front = (
            (front << 1) | (front >> 1) | (front << stride) | (front >> stride)
        ) & ~reached
        hit = front & goal
        if hit:
            return score + price
        reached |= front
    return score


def compile_rows(patterns, rules):
    plans = validate_contacts(patterns, rules)
    sites, impact = [], []
    stream = iter(RANKINGS)
    for o, h in patterns:
        possible = sorted(ball(o, RADIUS) - (o | h))
        length = next(stream)
        ordered = []
        for _ in range(length):
            j = next(stream)
            if j == 255:
                j += next(stream)
            ordered.append(possible[j])
        require(length <= 126 and len(set(ordered)) == length, "invalid site list")
        sites.append(ordered)
        impact.append(geometry(o, h, ordered))
    require(next(stream, None) is None, "unexpected priorities")
    bits = [{p: 1 << j for j, p in enumerate(row)} for row in sites]

    def encode(m, points):
        return sum(bits[m].get(p, 0) for p in points)

    rows, table = [], []
    for i, row in enumerate(rules):
        maps = {}
        out = []
        for j, (shift, required, kids) in enumerate(row):
            ordered, tests, mode = plans.get((i, j), (kids, (), 0))
            require(0 <= shift < 64 and 0 <= len(kids) <= 3, "invalid branch")
            require((mode in (1, 2) if tests else mode == 0), "invalid orientation")
            reverse = mode == 2
            kind = (len(ordered), len(tests) + 1, reverse)
            targets = []
            for owner, (m, t, b) in enumerate(ordered):
                if (m, t) not in maps:
                    maps[m, t] = tuple(bits[m].get(move(p, t), 0) for p in sites[i])
                base = encode(m, b)
                tests_here = [encode(m, test[owner]) for test in tests]
                if (owner == 0) != reverse:
                    # X avoids the prefix strictly before its first hit.
                    masks = [base]
                    for item in tests_here:
                        masks.append(masks[-1] | item)
                else:
                    # For Y the last slot has no contact requirement.
                    masks = [base | item for item in tests_here] + [base]
                targets.append((m, maps[m, t], tuple(masks)))
            token = len(table) * 64 + shift
            table.append(targets)
            out.append((token, encode(i, required), kind, targets))
        rows.append(out)
    return rows, table, impact


def view(t, kind):
    d, h, _ = kind
    return np.frombuffer(t, dtype=np.int32).reshape(-1, 2 + d * h)


def populate(rows, groups, states, idx, project):
    while idx < len(states):
        key = states[idx]
        extra = key >> 11
        places = frontier(extra)
        for token, reject, kind, children in rows[key & 2047]:
            if reject & extra:
                continue
            record = [idx, token]
            for m, transfer, masks in children:
                known = 0
                for h in places:
                    known |= transfer[h]
                for req in masks:
                    record.append(project(m, known | req))
            groups[kind].extend(record)
        idx += 1


class StateTable:
    # Width is 11 template bits and at most 126 obstacle bits.
    def __init__(self):
        self.data = bytearray()

    def __len__(self):
        return len(self.data) // 18

    def __getitem__(self, index):
        pos = 18 * index
        if pos < 0 or pos + 18 > len(self.data):
            raise IndexError(index)
        return int.from_bytes(self.data[pos : pos + 18], "little")

    def __iter__(self):
        data = self.data
        for j in range(0, len(data), 18):
            yield int.from_bytes(data[j : j + 18], "little")

    def append(self, key):
        self.data.extend(key.to_bytes(18, "little"))

    def extend(self, keys):
        for key in keys:
            self.append(key)


def seed_graph(rows):
    states = StateTable()
    states.append(0)
    ids = {0: 0}
    groups = defaultdict(lambda: array.array("i"))
    require(array.array("i").itemsize == 4, "32-bit indices required")

    def project(m, raw):
        tail = raw & (raw - 1)
        # The two lowest set bits have highest priority.
        subset = raw ^ (tail & (tail - 1))
        if subset >> KEEP:
            subset = raw & -raw
        require(not subset & ~raw, "incorrect seed projection")
        key = (subset << 11) | m
        dest = ids.get(key)
        if dest is None:
            dest = ids[key] = len(states)
            states.append(key)
        return dest

    populate(rows, groups, states, 0, project)
    return states, groups


RADIX = 558_000_000


def up(a, b):
    return (a * b + RADIX - 1) // RADIX


def tables(v, children, h, reverse, exact):
    x = [v[j] for j in children[:h]]
    y = [v[j] for j in children[h : 2 * h]]
    if len(children) == 3 * h:
        y = [up(c, v[j]) if exact else c * v[j] for c, j in zip(y, children[2 * h :])]
    if reverse:
        x, y = y, x
    for i in range(1, h):
        x[i] = np.minimum(x[i], x[i - 1])
    for i in range(h - 1):
        y[i] = np.minimum(y[i], y[-1])
    return x, y


def costs(y):
    high = y[0]
    c = [high]
    for z in y[1:]:
        c.append(np.maximum(z - high, 0))
        high = np.maximum(high, z)
    return c


def terms(v, children, kind, exact=False):
    d, h, reverse = kind
    if d == 0:
        return RADIX if exact else 1.0
    if h == 1:
        value = v[children[0]]
        for j in children[1:]:
            value = up(value, v[j]) if exact else value * v[j]
        return value
    x, y = tables(v, children, h, reverse, exact)
    c = costs(y)
    if exact:
        return np.minimum(up(x[0], y[-1]), sum(up(t, z) for t, z in zip(c, x)))
    return np.minimum(x[0] * y[-1], sum(t * z for t, z in zip(c, x)))


def chunks(data, width):
    size = 1_500_000 // width
    for j in range(0, len(data), size):
        yield slice(j, j + size)


def operator(groups, rate, start=None, indices=None):
    blocks = []
    powers = (1.0 / float(rate)) ** np.arange(64)
    for kind, t in groups.items():
        data = view(t, kind)
        if start is not None:
            data = data[start.get(kind, 0) :]
        for cut in chunks(data, data.shape[1]):
            idx, token, *children = data[cut].T
            lo, hi = int(idx[0]), int(idx[-1]) + 1
            blocks.append((kind, slice(lo, hi), idx - lo, powers[token & 63], children))

    def apply(v):
        out = np.full(len(v), 1.85e-07)
        if indices is not None:
            v = interpolated(v, indices, float(rate))
        for kind, dst, parent, scale, children in blocks:
            out[dst] += np.bincount(parent, weights=scale * terms(v, children, kind))
        return out

    return apply


def solve(n, groups, rate, init=None, indices=None):
    apply = operator(groups, rate, indices=indices)
    values = np.zeros(n) if init is None else init.copy()
    sample = np.linspace(0, n - 1, min(n, 2500), dtype=int)
    images = []
    residues = []
    for it in range(160):
        image = apply(values)
        err = image - values
        require(np.isfinite(image).all(), "nonfinite proposal")
        if np.max(np.abs(err)) < 2.0e-10:
            return image
        if len(images) == 8:
            images.pop(0)
            residues.pop(0)
        images.append(image)
        residues.append(err[sample])
        values = image.copy()
        if it > 8:
            mat = np.array(residues)
            weights = np.linalg.lstsq((mat[:-1] - mat[-1]).T, -mat[-1], rcond=1e-11)[0]
            if np.max(np.abs(weights)) < 400:
                for a, b in zip(weights, images[:-1]):
                    values += a * (b - image)
    raise ArithmeticError("no proposal")


# All proof inequalities below are computed from integer child numerators.
def certify(n, groups, proposal, indices):
    require(
        proposal.shape == (n,) and proposal.min() > 0 and proposal.max() < 3,
        "proposal range",
    )
    v = np.rint(proposal * RADIX).astype(np.int64)
    require(v.min() > 0 and v.max() <= 3 * RADIX, "invalid numerator")
    p, q = RATE.numerator, RATE.denominator
    require(1 <= q and p >= 4 * q, "rate range")
    require(indices.min() >= 0 and indices.max() <= n, "interpolation reference range")
    v = interpolated(v, indices, RATE, exact=True)
    require(v.min() >= 0 and v.max() <= 3 * RADIX, "interpolation values")
    powers = np.array(
        [(RADIX * q**s + p**s - 1) // p**s for s in range(64)], dtype=np.int64
    )
    count = sum(len(view(t, kind)) for kind, t in groups.items())
    require(27 * RADIX**2 + RADIX < 2**63, "product overflow")
    require(27 * max(count, 13) * RADIX < 2**63, "sum overflow")
    totals = np.zeros(n, dtype=np.int64)
    seen = np.zeros(n, dtype=bool)
    for kind, t in groups.items():
        d, h, _ = kind
        data = view(t, kind)
        require(d in range(4) and 1 <= h <= 13 and (h == 1 or d >= 2), "bad width")
        for cut in chunks(data, data.shape[1]):
            i, s, *x = data[cut].T
            require(
                i.min() >= 0 and i.max() < n and (i[:-1] <= i[1:]).all(), "bad parents"
            )
            require(all(j.min() >= 0 and j.max() < len(v) for j in x), "bad children")
            raw = terms(v, x, kind, exact=True)
            require(
                np.min(raw) >= 0 and np.max(raw) <= 27 * RADIX, "raw term out of range"
            )
            values = up(powers[s & 63], raw)
            edges = np.r_[0, np.flatnonzero(i[1:] != i[:-1]) + 1]
            totals[i[edges]] += np.add.reduceat(values, edges)
            seen[i[edges]] = True
    slack = int((v[:n] - totals).min())
    require(seen.all() and slack > 0, "supersolution failed")
    print(
        json.dumps(
            {"equations": n, "terms": count, "minimum_slack": slack, "scale": RADIX}
        )
    )


# These approximate sensitivities guide only the choice of states and edges.
def price_weights(groups, v, rate):
    powers = (1.0 / float(rate)) ** np.arange(64)
    weights = {}
    for kind, t in groups.items():
        d, h, reverse = kind
        if d == 0:
            continue
        data = view(t, kind)
        w = np.empty((len(data), data.shape[1] - 2), dtype=np.float16)
        weights[kind] = w
        for cut in chunks(data, data.shape[1]):
            idx, token, *children = data[cut].T
            scale = powers[token & 63] / v[idx]
            if h == 1:
                for child in children:
                    scale *= v[child]
                w[cut] = scale[:, None]
                continue
            x, y = tables(v, children, h, reverse, False)
            c = costs(y)
            g = [0] * h
            last = 0
            for i in reversed(range(h)):
                g[i] = np.where(c[i] > 0, x[i] - last, 0)
                last = np.where(c[i] > 0, x[i], last)
            for i in range(h):
                first, later = c[i] * x[i] * scale, g[i] * y[i] * scale
                if reverse:
                    first, later = later, first
                w[cut, i] = first
                w[cut, h + i] = later
                if d == 3:
                    w[cut, 2 * h + i] = later
    return weights


def pressure(groups, v, rate, previous):
    weights = price_weights(groups, v, rate)
    score = np.ones(len(v), dtype=np.float32)
    if previous is not None:
        score[: len(previous)] = previous
        score[len(previous) :] = 0.0
    for _ in range(6 if previous is not None else 18):
        updated = np.zeros(len(v))
        for kind, w in weights.items():
            data = view(groups[kind], kind)
            for cut in chunks(data, data.shape[1]):
                block = data[cut]
                weight = score[block[:, 0], None] * w[cut]
                updated += np.bincount(
                    block[:, 2:].ravel(), weights=weight.ravel(), minlength=len(v)
                )
        score = (updated / updated.sum()).astype(np.float32)
    return score, weights


def projector(states, v, start=0):
    # Sort each template by decreasing proposed value. A bit represents an
    # eligible state, so the highest surviving bit is our proposed choice.
    by_label = [array.array("i") for _ in range(1186)]
    for j in np.argsort(v[start:])[::-1].tolist():
        j += start
        by_label[states[j] & 2047].append(j)
    index = [None] * 1186
    for m, ids in enumerate(by_label):
        if not ids:
            continue
        masks = [states[j] >> 11 for j in ids]
        n = len(ids)
        allbits = (1 << n) - 1
        data = b"".join(w.to_bytes(16, "little") for w in masks)
        image = np.frombuffer(data, dtype=np.uint8).reshape(n, -1)
        bits = np.unpackbits(image, axis=1, bitorder="little")
        planes = np.packbits(1 - bits.T, axis=1, bitorder="little")
        avoid = [int.from_bytes(row, "little") for row in planes]
        # Accelerate the first 48 positions in groups of six. For each raw
        # pattern on a group, forbid every state needing a missing bit.
        tables = []
        for lo in range(0, 48, 6):
            entries = [allbits]
            for mask in avoid[lo : lo + 6]:
                entries = (
                    entries * 2
                    if mask == allbits
                    else [x & mask for x in entries] + entries
                )
            tables.append(entries)
        index[m] = masks, ids, tables, avoid

    def best(m, w):
        group = index[m]
        if not group:
            return -1
        masks, ids, t, avoid = group
        allowed = (
            t[0][w & 63]
            & t[1][(w >> 6) & 63]
            & t[2][(w >> 12) & 63]
            & t[3][(w >> 18) & 63]
            & t[4][(w >> 24) & 63]
            & t[5][(w >> 30) & 63]
            & t[6][(w >> 36) & 63]
            & t[7][(w >> 42) & 63]
        )
        complement = ~w
        while allowed:
            slot = allowed.bit_length() - 1
            bad = masks[slot] & complement
            if not bad:
                return ids[slot]
            allowed &= avoid[(bad & -bad).bit_length() - 1]
        return -1

    return best


def collect(states, table, groups, score, weights, loss):
    ids = {}
    codes = []
    mass = array.array("d")
    changes = {}
    while weights:
        kind, w = weights.popitem()
        _, h, _ = kind
        data = view(groups[kind], kind)
        offsets = array.array("i")
        refs = array.array("i")
        width = data.shape[1]
        for cut in chunks(data, width):
            block = data[cut]
            importance = score[block[:, 0], None] * w[cut]
            row, col = np.nonzero(importance >= loss)
            locations = (row + cut.start) * width + 2 + col
            previous = None
            for parent, tag, j, child, value, pos in zip(
                block[row, 0].tolist(),
                (block[row, 1] >> 6).tolist(),
                col.tolist(),
                block[row, col + 2].tolist(),
                importance[row, col].tolist(),
                locations.tolist(),
            ):
                side, test = divmod(j, h)
                source = parent, tag, side
                if source != previous:
                    m, transfer, options = table[tag][side]
                    extra = states[parent] >> 11
                    known = 0
                    while extra:
                        bit = extra.bit_length() - 1
                        known |= transfer[bit]
                        extra ^= 1 << bit
                    previous = source
                code = ((known | options[test]) << 11) | m
                if code == states[child]:
                    continue
                key = ids.get(code)
                if key is None:
                    key = ids[code] = len(codes)
                    codes.append(code)
                    mass.append(value)
                else:
                    mass[key] += value
                offsets.append(pos)
                refs.append(key)
        changes[kind] = np.asarray(offsets), np.asarray(refs)
    for state in states:
        j = ids.get(state)
        if j is not None:
            mass[j] = 0.0
    return codes, mass, changes


def grow(states, groups, rows, v, impact, codes, mass, limit):
    project = projector(states, v)
    matches = array.array("i", (project(code & 2047, code >> 11) for code in codes))
    require(min(matches) >= 0, "lost projection")
    discount = [(4 + len(row)) ** (-0.35) for row in rows]
    priority = np.zeros(len(codes))
    for j, (code, h, w) in enumerate(zip(codes, matches, mass)):
        if w == 0:
            continue
        m = code & 2047
        subset = states[h] >> 11
        score = potential(impact[m], subset, (code >> 11) ^ subset)
        priority[j] = w * score * discount[m]
    candidates = np.argsort(-priority, kind="stable")[:limit]
    n0 = len(states)
    new_states = [codes[j] for j in candidates.tolist() if priority[j]]
    # Nearby source masks tend to share child lookups.
    new_states.sort(key=lambda code: (code & 2047, code >> 11))
    states.extend(new_states)
    del new_states
    del candidates, priority
    cache = {}

    def lookup(m, r):
        code = (r << 11) | m
        h = cache.get(code)
        if h is None:
            h = project(m, r)
            if h < 0 or (states[h] & 2047) != m or states[h] & ~code:
                raise ArithmeticError("invalid extension")
            if len(cache) > 350_000:
                cache.clear()
            cache[code] = h
        return h

    populate(rows, groups, states, n0, lookup)
    return matches


def refine(storage, groups, rows, table, impact, v, previous, rate, limit, loss):
    score, weights = pressure(groups, v, rate, previous)
    states = list(storage)
    codes, mass, changes = collect(states, table, groups, score, weights, loss)
    n0 = len(states)
    start = {k: len(view(t, k)) for k, t in groups.items()}
    matches = grow(states, groups, rows, v, impact, codes, mass, limit)
    if n0 < len(states):
        v = np.pad(v, (0, len(states) - n0))
        v[n0:] = operator(groups, rate, start)(v)[n0:]
    additions = projector(states, v, n0)
    for j, code in enumerate(codes):
        h = additions(code & 2047, code >> 11)
        if h >= 0 and v[h] < v[matches[j]]:
            matches[j] = h
        target = states[matches[j]]
        if (target ^ code) & 2047 or target & ~code:
            raise ArithmeticError("inadmissible change")
    # A request occurs at a particular child slot in the flattened table.
    # Every occurrence of this code permits the same checked replacement.
    chosen = np.asarray(matches, dtype=np.int32)
    for kind, (offset, refs) in changes.items():
        np.frombuffer(groups[kind], dtype=np.int32)[offset] = chosen[refs]
    storage.extend(states[n0:])
    return v, score


# The scaling proof only uses the inequalities checked after relaxation.
def check_exponents(patterns, rules):
    values = [5 * len(o) - 1 for o, h in patterns]
    for _ in range(30):
        new = []
        for i, row in enumerate(rules):
            upper = min(
                5 * shift + sum(values[m] - 1 for m, t, b in kids)
                for shift, required, kids in row
            )
            new.append(min(values[i], upper))
        if new == values:
            break
        values = new
    for i, row in enumerate(rules):
        require(0 < values[i] < 5 * len(patterns[i][0]), "exponent range")
        for shift, required, kids in row:
            require(
                values[i] <= 5 * shift + sum(values[m] - 1 for m, t, b in kids),
                "invalid exponent assignment",
            )


DISTANCE = 2
LAST_THRESHOLD = 4.5e-09


# Index n has value zero and the remaining new indices encode insertion
# bounds. Each chain is evaluated from the deepest request back to its start.
def interpolated(v, indices, rate, exact=False):
    padded = np.append(v, 0)
    value = padded[indices[:, -1]]
    if exact:
        p, q = rate.numerator, rate.denominator
        require((3 * RADIX + 1) * (p + q) < 2**63, "interpolation overflow")
    for refs in reversed(indices[:, :-1].T):
        if exact:
            value = (p * padded[refs] + q * value + p + q - 1) // (p + q)
        else:
            value = (rate * padded[refs] + value) / (rate + 1.0)
    return np.concatenate((padded, value))


def complete(storage, groups, table, impact, v, previous, rate):
    score, weights = pressure(groups, v, rate, previous)
    states = list(storage)
    n = len(states)
    project = projector(states, v)
    # Requests still using very small projections often benefit more.
    threshold = np.fromiter(
        (1.5e-09 if (key >> 11).bit_count() <= 2 else LAST_THRESHOLD for key in states),
        dtype=np.float32,
    )
    chains = array.array("i")
    cache = {}
    direct = [a[4] for a in impact]
    adjacent = [a[5] for a in impact]

    def choose(m, raw):
        key = (raw << 11) | m
        dest = cache.get(key)
        if dest is not None:
            return dest
        path = []
        for k in range(DISTANCE + 1):
            j = project(m, raw)
            if j < 0 or (states[j] & 2047) != m or (states[j] >> 11) & ~raw:
                raise ArithmeticError("invalid interpolation projection")
            path.append(j)
            if k == DISTANCE:
                break
            extra = raw ^ (states[j] >> 11)
            if not extra:
                break
            # A missing obstacle beside the core can always be inserted.
            if extra & direct[m]:
                path.append(n)
                break
            # Ask for absence at the neighbors of all omitted obstacles.
            larger = raw
            steps = adjacent[m]
            while extra:
                b = extra.bit_length() - 1
                larger |= steps[b]
                extra ^= 1 << b
            if larger == raw:
                break
            raw = larger
        if all(j == path[0] for j in path):
            dest = path[0]
        else:
            dest = n + 1 + len(chains) // (DISTANCE + 1)
            chains.extend(path + [path[-1]] * (DISTANCE + 1 - len(path)))
        if len(cache) > 220_000:
            cache.clear()
        cache[key] = dest
        return dest

    while weights:
        kind, w = weights.popitem()
        _, h, _ = kind
        data = view(groups[kind], kind)
        width = data.shape[1]
        for cut in chunks(data, width):
            block = data[cut]
            importance = score[block[:, 0], None] * w[cut]
            row, col = np.nonzero(importance >= threshold[block[:, 2:]])
            new = array.array("i")
            last = None
            for parent, tag, j, child in zip(
                block[row, 0].tolist(),
                (block[row, 1] >> 6).tolist(),
                col.tolist(),
                block[row, col + 2].tolist(),
            ):
                side, test = divmod(j, h)
                source = parent, tag, side
                if source != last:
                    m, transfer, options = table[tag][side]
                    extra = states[parent] >> 11
                    known = 0
                    while extra:
                        b = extra.bit_length() - 1
                        known |= transfer[b]
                        extra ^= 1 << b
                    last = source
                raw = known | options[test]
                if states[child] == ((raw << 11) | m):
                    new.append(child)
                else:
                    new.append(choose(m, raw))
            block[row, col + 2] = np.asarray(new)
    out = np.asarray(chains).reshape(-1, DISTANCE + 1)
    print("interpolations", len(out), flush=True)
    return out


def main():
    patterns, rules = parse()
    rules = simplify(patterns, rules)
    check_exponents(patterns, rules)
    rows, table, impact = compile_rows(patterns, rules)
    ball.cache_clear()
    states, groups = seed_graph(rows)
    v = solve(len(states), groups, PROPOSAL)
    score = None
    for i in range(STEPS):
        v, score = refine(
            states, groups, rows, table, impact, v, score, PROPOSAL, ADD, LOSS
        )
        print("refinement", i + 1, "states", len(states), flush=True)
        if i + 1 < STEPS:
            apply = operator(groups, PROPOSAL)
            for _ in range(6):
                v = apply(v)
            del apply
    apply = operator(groups, 4.218)
    for _ in range(10):
        v = apply(v)
    del apply
    indices = complete(states, groups, table, impact, v, score, 4.218)
    n = len(states)
    del states, rows, table, impact, score
    v = solve(n, groups, RATE, v, indices)
    certify(n, groups, v, indices)
    print(json.dumps({"interval": ["4.00253", str(RATE)]}))


if __name__ == "__main__":
    main()
