pro virialrad,rmax,totmass,alpha,beta,gamma,rvir,rhonorm,conc=conc

; if requested, set the virial radius according to concentration
if (keyword_set(conc)) then begin
   rvir = a * conc
   print,'Virial radius =',rvir
   print,''
   goto,FINISHED
endif


; We assume the virial radius is the radius at which the average density is
; equal to 200 times the critical density
; (This doesn't really work very well...go with concentration for now.)

virfactor = 200

rmax = double(rmax)
totmass = double(totmass)
alpha = double(alpha)
beta = double(beta)
gamma = double(gamma)

print,''
;rho_crit = totmass / (4./3. * !pi * rmax^3)
rho_crit = 4.03d-16 * (1./1.56) ; 1.d7 Msun / ly^3
print,'Critical density = ',rho_crit

r = dindgen(100001)/100000. * rmax

rho = rhonorm/((r)^gamma*(1.d0+(r)^alpha)^((beta-gamma)/alpha))

wh = where(abs(virfactor*rho_crit-rho) eq min(abs(virfactor*rho_crit-rho)),nwh)

if (nwh eq -1) then begin
   print,'Failed to find closest match.'
endif else begin
   rvir = max(r[wh])
   print,'nwh = ',nwh
   print,'Virial radius = ',rvir
endelse
print,''
FINISHED:
end
