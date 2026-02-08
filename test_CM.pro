pro test_CM,filename,rad,cmvec,dat=dat,plot=plot,zoom=zoom

rad = double(rad)
if keyword_set(zoom) then begin
   pdim=zoom
   zoomfac = 100./double(zoom)
endif else begin
   pdim=100
   zoomfac=1.d0
endelse

if (keyword_set(dat)) then begin
   openr,1,'nbody.dat'
   readf,1,npart,tpos0,iter0
   readf,1,alpha,beta,gamma,raniso,rhonorm,rvir
   close,1
   readcol,'nbody.dat',format='d,d,d,d,d,d,d,d',x,y,z,vx,vy,vz,m,pot
endif else begin
   readsdf,filename,s,nobj,/nbody
   tpos = sdf_getdouble(filename,'tpos')
   iter = sdf_getdouble(filename,'iter')
   x = s.x
   y = s.y
   z = s.z
   m = s.mass
endelse

if keyword_set(plot) then begin
   winsize=900
   window,xsi=winsize,ysi=winsize,xpos=50
   plot,x,y,psym=3,xmargin=[0,0],ymargin=[0,0],xra=[-pdim,pdim],yra=[-pdim,pdim],$
        xstyle=1,ystyle=1
   tvmax = double(winsize)
   radtv = rad * tvmax/200. * zoomfac
endif

; Get approximate CM, using entire particle list
xcm = total(x*m)/total(m)
ycm = total(y*m)/total(m)
zcm = total(z*m)/total(m)
cmvec = [xcm,ycm,zcm]

if keyword_set(plot) then begin
   oplot,[0],[0],psym=2,symsize=2,color='0000FF'x
endif


; Recenter particle list, refine using the specified radius
r = sqrt((x-xcm)^2+(y-ycm)^2+(z-zcm)^2)
wh = where(r lt rad)
xcm = total(x[wh]*m[wh])/total(m[wh])
ycm = total(y[wh]*m[wh])/total(m[wh])
zcm = total(z[wh]*m[wh])/total(m[wh])
cmvec = [xcm,ycm,zcm]

if keyword_set(plot) then begin
   oplot,[xcm],[ycm],psym=4,symsize=2,color='0000FF'x
   radxcm = (xcm+100)*tvmax/200.  
   radycm = (ycm+100)*tvmax/200.  
   tvcircle,radtv,radxcm,radycm,color='0000FF'x
endif


; Recenter particle list, refine again using half the specified radius
r = sqrt((x-xcm)^2+(y-ycm)^2+(z-zcm)^2)
wh = where(r lt rad/2.)
xcm = total(x[wh]*m[wh])/total(m[wh])
ycm = total(y[wh]*m[wh])/total(m[wh])
zcm = total(z[wh]*m[wh])/total(m[wh])
cmvec = [xcm,ycm,zcm]

if keyword_set(plot) then begin
   oplot,[xcm],[ycm],psym=4,symsize=2,color='00FFFF'x
   radxcm = (xcm+100)*tvmax/200.  
   radycm = (ycm+100)*tvmax/200.  
   tvcircle,radtv/2.,radxcm,radycm,color='00FFFF'x
endif


; Recenter particle list, refine again using 1/8 the specified radius
r = sqrt((x-xcm)^2+(y-ycm)^2+(z-zcm)^2)
wh = where(r lt rad/8.)
xcm = total(x[wh]*m[wh])/total(m[wh])
ycm = total(y[wh]*m[wh])/total(m[wh])
zcm = total(z[wh]*m[wh])/total(m[wh])
cmvec = [xcm,ycm,zcm]

if keyword_set(plot) then begin
   oplot,[xcm],[ycm],psym=4,symsize=2,color='F0CF0C'x
   radxcm = (xcm+100)*tvmax/200.  
   radycm = (ycm+100)*tvmax/200.  
   tvcircle,radtv/8.,radxcm,radycm,color='F0CF0C'x
endif

; Recenter particle list, refine again using 1/16 the specified radius
r = sqrt((x-xcm)^2+(y-ycm)^2+(z-zcm)^2)
wh = where(r lt rad/16.)
xcm = total(x[wh]*m[wh])/total(m[wh])
ycm = total(y[wh]*m[wh])/total(m[wh])
zcm = total(z[wh]*m[wh])/total(m[wh])
cmvec = [xcm,ycm,zcm]

if keyword_set(plot) then begin
   oplot,[xcm],[ycm],psym=4,symsize=2,color='00FF00'x
   radxcm = (xcm+100)*tvmax/200.
   radycm = (ycm+100)*tvmax/200.
   tvcircle,radtv/16.,radxcm,radycm,color='00FF00'x
endif



print,''
print,filename+' CM = ',cmvec
print,radxcm,radycm
print,''
end


