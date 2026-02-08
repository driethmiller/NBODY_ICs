pro plotdf,filename,modelname,plummer=plummer,zoomx=zoomx,zoomy=zoomy,compare=compare,$
           psplot=psplot,xlog=xlog,ylog=ylog

  if n_elements(filename) eq 0 then begin
     readcol,'distfunc.dat',format='d,d',df,q
  endif else readcol,filename,df,q
  is_mono,df

  if (keyword_set(psplot)) then begin
     set_plot,'ps'
     device,file='distfunc.eps',/encapsulated,/color
     loadct,39
  endif
  
  
  if (keyword_set(zoomx)) then begin
     if n_elements(zoomx) eq 0 then begin
        print,'Enter xmin:'
        read,xmin
        print,'Enter xmax:'
        read,xmax
     endif
  endif else zoomx = [min(q),max(q)]
  
  if keyword_set(zoomy) then begin
     if n_elements(zoomy) eq 0 then begin
        print,'Enter ymin:'
        read,ymin
        print,'Enter ymax:'
        read,ymax
     endif
  endif else zoomy = [min(df),max(df)]

  if n_elements(modelname) eq 0 then modelname = ''

  plot,q,df,psym=4,title=modelname+'Distribution Function',xtitle='q',ytitle='df',$
       charsize=1.5,$
       ylog=ylog,yra=zoomy,ystyle=1,$
       xlog=xlog,xra=zoomx,xstyle=1
  

  ;; Setting specificaly for Plummer model test. *********************
  if (keyword_set(plummer)) then begin
     openr,1,'nbody.dat'
     readf,1,numparts,tpos,iter
     readf,1,alpha,beta,gamma,raniso,rhonorm,rvir
     close,1
     G=1.d0
     totmass=total(mass)
     
     CONST = 256.*sqrt(2.)/693. * 1./(2.*!dpi^2*totmass)*$
             (3./(4.*!dpi*G))^5.*rhonorm^(-4.)*(11.*9./4.)
     df_plummer = CONST*q^(7./2.)
     oplot,q,df_plummer,psym=4,color='0000FF'x
     testdf = 3./(7*!pi^3)*(2*q)^(7./2.)
     oplot,q,testdf,color='FFFF00'x
  endif
  ;; *****************************************************************
  
  if (keyword_set(compare)) then begin
     if n_elements(compare) eq 0 then begin
        print,'Enter comparison distfunc file:'
        compfile=''
        read,compfile
        compare=compfile
     endif
     readcol,compare,format='d,d',compdf,compq
     if (keyword_set(psplot)) then begin
        oplot,compq,compdf,color=254,psym=4,symsize=0.3
        XYOutS,.63,.24,/normal,'black = calculated distfunc'
        XYOutS,.63,.21,/normal,'red = known distfunc',color=254
     endif else begin
        oplot,compq,compdf,psym=4,color='0000FF'x
        XYOutS,/normal,.15,.9,'white = equal r gridding',charsize=1.5
        XYOutS,/normal,.15,.86,'red = equal q gridding',color='0000FF'x,charsize=1.5
     endelse
  endif

  if (keyword_set(psplot)) then begin
     device,/close
     set_plot,'x'
  endif
  
end
