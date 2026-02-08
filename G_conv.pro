pro G_conv

print,'In your physical units, what is G?'
Gphys=0.d0
read,Gphys

print,'How should distance scale?'
print,'Code distance = ?'
read,codeX
print,'Physical distance = ?'
read,physX

print,''
print,'How should time scale?'
print,'Code time = ?'
read,codeT
print,'Physical time = ?'
read,physT

; Calculate the ratio of physMass to codeMass                                                         
physMcodeM = Gphys * (physX^3 / codeX^3) * (codeT^2 / physT^2)

print,''
print,'What are physical units of mass?'
read,physM

codeM = physM / physMcodeM

print,''
print,'CodeM = ',strcompress(codeM,/remove_all)
print,'Ratio (physM/codeM): '+strcompress(physM,/remove_all)+'/'+strcompress(codeM,/remove_all)
end
