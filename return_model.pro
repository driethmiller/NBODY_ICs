function return_model,alpha,beta,gamma

if (alpha eq 1 and beta eq 3 and gamma eq 1) then begin
   model='NFW Model'
endif else if (alpha eq 1 and beta eq 4 and gamma eq 1) then begin
   model='Hernquist Model'
endif else if (alpha eq 1.5 and beta eq 3 and gamma eq 1.5) then begin
   model='Moore Model'
endif else if (alpha eq 1 and beta eq 4 and gamma eq 2) then begin
   model='Jaffe Model'
endif else if (alpha eq 2 and beta eq 5 and gamma eq 0) then begin
   model='Plummer Model'
endif else if (alpha eq 2 and beta eq 3 and gamma eq 0) then begin
   model='King Model'

endif else model='alpha = '+strn(alpha)+'beta = '+strn(beta)+'gamma = '+strn(gamma)

return,model
end
