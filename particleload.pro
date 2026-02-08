pro particleload,r,logr,mofr,psi,q,df,nparticles,raniso,x,y,z,vx,vy,vz,mass,rhonorm,rejcheck=rejcheck,dfcheck=dfcheck

; Create an N-body realization of the spherical system specified by the radial
; grid r, logr, the mass profile mofr, the potential psi, and the distribution
; function df tabulated on the grid q of values Q = E - L^2/2r_a. E is the
; binding energy, L is the angular momentum, and r_a is the anisotropy radius
; (raniso).

; First space particles uniformly in enclosed mass to obtain radii.
; Assume equal mass per particle. Mass normalization matches the set of units
; defined by the choice of rhonorm and the definitions G = a = 1.

; Changed variable names so that psi represents the potential, while phi is
; an angle.

; This version of particleload has been modified from the original
; version , to use a more efficient rejection method in the case of
; anisotropic velocity distribution.  (Also, it has been modified to
; fit your tv.)

white='FFFFFF'x
black='000000'x
red='0000FF'x
pink='FFCCFF'x
gold='0FC0FC'x
yellow='00FFFF'x
mint='CCFFCC'x
green='00FF00'x
bluegreen='C0FC0F'x
cyan='FFFF00'x
superblue='F0CF0C'x
blue='FF0000'x
indigo='FF9999'x
lavender='FFCCCC'x
magenta='CC00CC'x
purple='FF00FF'x


wh = where(finite(df))
dfmax = max(df[wh])
if n_elements(dfmax gt 1) then dfmax = dfmax[0]
;print,dfmax

nr=n_elements(r)

;; Plot the original mass function.
;plot,r,mofr,psym=4,/xlog,/ylog

;; *************************************************************
;; This is what was originally here.  Sets up masses linearly between
;; 0 and the max extent of mofr.  Let's change this so that masses
;; are placed logarithmically between these extrema.  Maybe this will
;; preserve resolution in the center.
;;
 newm=(dindgen(nparticles)+1.d0)/double(nparticles)*mofr[nr-1]
;;
;; *************************************************************
;stop
;newlogm = (dindgen(nparticles)+1.d0)/double(nparticles) * $
;          (max(alog10(mofr))-min(alog10(mofr))) + min(alog10(mofr))
;newm = 10^(newlogm)

;print,'inverting logr(m) to m(logr)'
invertfunction,logr,mofr,newm,newlogr;,/plot

newr=exp(newlogr)

;; Overplot the newly regridded mass function.  Should preserve points 
;; in the center.
;oplot,newr,newm,psym=4,color='0000FF'x

logpsi=alog(psi)
;print,'inverting logpsi(m) to m(logpsi)'
invertfunction,logpsi,mofr,newm,newlogpsi;,/plot
newpsi=exp(newlogpsi)

; Choose angular position randomly

;r = newr
;theta = !dpi*randomu(seed,nparticles)
phi = 2.d0*!dpi*randomu(seed,nparticles)

costheta=randomu(seed,nparticles)*2.d0-1.d0
sintheta=sqrt(1.d0-costheta^2)

sinphi=sin(phi)
cosphi=cos(phi)

x=newr*sintheta*cosphi
y=newr*sintheta*sinphi
z=newr*costheta

; Loop through particles to assign velocities, according to DF.

vx=dblarr(nparticles)
vy=dblarr(nparticles)
vz=dblarr(nparticles)

vr=dblarr(nparticles)
vtheta=dblarr(nparticles)
vphi=dblarr(nparticles)

mass=dblarr(nparticles)+mofr(nr-1)/double(nparticles)
logdf=alog(df)
np=alog10(nparticles) ; this is involved in the selection criterion for the band-aid

for i=0L,nparticles-1 do begin
  if (i mod 100 eq 0) then print,i,' of '+strcompress(nparticles,/remove_all)
  ;if (i lt 1000 and i mod 100 eq 0) then print, i
  ;if ((i mod 1000) eq 0) then print, i
   
   psi0=newpsi[i]		; the potential at this location
   vesc=sqrt(2.d0*psi0)
   vtmax = sqrt(2.d0*psi0/(1.d0+(newr[i]/raniso)^2))
   vphi_max = vtmax
   vtheta_max = vtmax

   ; If requested, display the rejection routine graphically.
   if (keyword_set(rejcheck)) then begin
      vr_array = (dindgen(1000)/1000.-0.5)*2.0*vesc
      vt_array = sqrt(vtmax^2*(1-vr_array^2/vesc^2))
      plot,vr_array,vt_array,psym=3,yra=[-vtmax,vtmax],xra=[-vesc,vesc],charsize=2,$
           title='Rejection Check',xtitle='radial velocity',ytitle='|tangental velocity|'
      oplot,vr_array,-vt_array,psym=3
      XYOutS, 0.15,0.19,/Normal, 'Indigo = attempted', charsize=1.5, color=indigo
      XYOutS, 0.15,0.17,/Normal, 'Green = accepted', charsize=1.5, color=green
      XYOutS, 0.15,0.15,/Normal, 'Red = failed and patched', charsize=1.5, color=red
      XYOutS, 0.8,0.17,/Normal, 'i = '+strn(i)+' of '+strn(nparticles-1),charsize=1.5
   endif

   ; If requested, display the rejection check via distribution function.
   if (keyword_set(dfcheck)) then begin
      plot,q,df,psym=-3,title='DF Rejection Check',xtitle='q',ytitle='f(q)',charsize=1.5,/ylog
      XYOutS, 0.15,0.25,/Normal, 'White = Distribution Function', charsize=1.5
      XYOutS, 0.15,0.22,/Normal, 'Indigo = Test DF value', charsize=1.5, color=indigo
      XYOutS, 0.15,0.19,/Normal, 'Red = Potential at Location', charsize=1.5, color=red
      XYOutS, 0.15,0.16,/Normal, 'Yellow = Attempted Random', charsize=1.5, color=yellow
      XYOutS, 0.15,0.13,/Normal, 'Green = Accepted Random', charsize=1.5, color=green
      XYOutS, 0.8,0.17,/Normal, 'i = '+strn(i+1)+' of '+strn(nparticles),charsize=1.5
   endif

   ;if (abs(psi0-q[0]) lt 0.5*np*10^(-np+1)) then begin ; band-aid for the least-bound particle
   if (abs(psi0-q[0]) lt 1.d-8 *rhonorm) then begin
      print,"Particle is weakly bound to system:"
      COUNTERERROR:
      print,"psi0 = ",psi0,"   q[0] = ",q[0],"   diff = ",abs(psi0-q[0])
      vr[i]=sqrt(psi0/3.d0)
      vtheta[i]=sqrt(psi0/3.d0)
      vphi[i]=sqrt(psi0/3.d0)
      flag=i
      if (keyword_set(rejcheck)) then begin
         oplot,[vvr],[sqrt(vvtheta^2+vvphi^2)],psym=4,color=red,symsize=3,thick=3
         wait,3
      endif
   endif else begin

      done=0
      counter=0L
      while (done eq 0) do begin
         counter=counter+1

         if (counter gt 40000) then begin
            print,''
            print,'i = ',strcompress(i,/remove_all)+'. Counter tolerance exceeded.'
            ;print,'w = ',w,' testdf[0]=',testdf[0],' testdf[1]=',testdf[1]
            goto,COUNTERERROR
         endif
         
         vvr=(randomu(seed,1)*2.d0-1.d0)*vesc
         vvphi=(randomu(seed,1)*2.d0-1.d0)*vphi_max
         vvtheta=(randomu(seed,1)*2.d0-1.d0)*vtheta_max
         vvt = sqrt(vvphi^2+vvtheta^2)

         ; convert spherical to cartesian
         vvx = vvr*sintheta[i]*cosphi[i] + vvtheta*costheta[i]*cosphi[i] - vvphi*sinphi[i]
         vvy = vvr*sintheta[i]*sinphi[i] +vvtheta*costheta[i]*sinphi[i] + vvphi*cosphi[i]
         vvz = vvr*costheta[i] - vvtheta*sintheta[i]

         if (keyword_set(rejcheck)) then begin
           oplot,[vvr],[sqrt(vvtheta^2+vvphi^2)],psym=4,color=indigo
         endif

         bindingenergy=psi0-(vvx^2+vvy^2+vvz^2)/2.d0

         L = cross3d([x[i],y[i],z[i]],[vvx,vvy,vvz])
         angularmomentum2 = dot3d(L,L)

         testq=[bindingenergy-angularmomentum2/(2.d0*raniso^2),psi0]

         ellipse = vvr^2 / vesc^2 + vvt^2 / vtmax^2

         ;if the testq value lies in the range for which we've tabulated q
         if (testq[0] ge q[0]) then begin
            ;invertfunction,logdf,q,testq,logtestdf,/suppress
            ;print,min(q),max(q),testq
            invertfunction_old,logdf,q,testq,logtestdf
            testdf=exp(logtestdf)
            w=randomu(seed,1)*testdf[1]
            w=w[0]
             ; if a random number is chosen less than f(Q2)/f(Q1)
            testvalue = w
            comparison = testdf[0]; + 0.0335/(raniso > 1)^0.6
            ;print,'testdf after:',testdf
            if (keyword_set(dfcheck)) then begin
               xline = dindgen(100)
               Q0line = dblarr(100)+testdf[0]
               Q1line = dblarr(100)+testdf[1]
               oplot,xline,Q1line,psym=-3,color=red
               oplot,[testq[0]],[w],psym=4,color=yellow
            endif
            if (testvalue le comparison) then begin 
               vr[i]=vvr
               vtheta[i]=vvtheta
               vphi[i]=vvphi
               done=1
               vx[i]=vvx
               vy[i]=vvy
               vz[i]=vvz
               if (keyword_set(rejcheck)) then begin
                  oplot,[vvr],[sqrt(vvtheta^2+vvphi^2)],psym=4,color=green,symsize=1.5
                  wait,1
               endif
               if (keyword_set(dfcheck)) then begin
                  oplot,xline,Q0line,psym=-3,color=indigo
                  oplot,[testq[0]],[w],psym=4,symsize=2,color=green
                  wait,2
               endif
            endif
         endif
      endwhile
   endelse
endfor

; Recenter the velocity distribution to guarantee zero total linear momentum

vx=vx-total(mass*vx)/total(mass)
vy=vy-total(mass*vy)/total(mass)
vz=vz-total(mass*vz)/total(mass)


; *******************************************
; some options for plotting the velocity space
;maxrange=max([abs(vx),abs(vy)])

;plot,vx,vy,psym=3,xtitle='vx',ytitle='vy',title='Vx-Vy Velocity Space',charsize=1.5,$
;     xra=[-maxrange,maxrange],yra=[-maxrange,maxrange]

;wh = where(i eq flag)
;oplot,[vx[flag]],[vy[flag]],psym=4,color='0000FF'x

; *******************************************

end
