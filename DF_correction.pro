pro DF_correction,rhonorm,totmass,beta,raniso,Qmin,Qi,hyp2x,F2,hyp4x,F4,correction,plum_correct,$
                  verbose=verbose
  
; Distribution function assumes that the first entry in the Q array is
; zero, but this is not true.  So we apply a correction to the DF.
;
; This code is designed to correct the DF for any model, i.e. generic
; alpha, beta, gamma.  The array "plum_correct" is simply a test in
; the case of a Plummer model.

beta=double(beta)
a = 0.5d0
b2 = 2.d0-beta
b4 = 4.d0-beta
c = 1.5d0
n = n_elements(hyp2x)

xmin = 1.d0-(Qmin/Qi)
x0 = 1.d0

invertfunction_old,F2,hyp2x,xmin,F2_min;,/suppress
invertfunction_old,F4,hyp4x,xmin,F4_min;,/suppress
F2_0 = F2[n-1]
F4_0 = F4[n-1]

correction = -rhonorm*totmass^(-beta)*2*sqrt(Qi-Qmin)*Qi^(beta)*((beta-1)*beta/Qi^2*F2_min+$
                        (beta-2)*(beta-3)*totmass^2/(raniso^2*Qi^4)*F4_min)+ $
          rhonorm*totmass^(-beta)*2*sqrt(Qi)*Qi^(beta)*((beta-1)*beta/Qi^2*F2_0+$
                        (beta-2)*(beta-3)*totmass^2/(raniso^2*Qi^4)*F4_0)

plum_correct = 1.14286*rhonorm*(16.d0*Qi^(7./2.)-sqrt(Qi-Qmin)*(16*Qi^3+8*$
                               Qi^2*Qmin+6*Qi*Qmin^2+5*Qmin^3))

if (keyword_set(verbose)) then print,Qmin,Qi,correction,xmin

end


