import numpy as np, sys
f=open(sys.argv[1],'rb')
def rec(dt):
    n=np.fromfile(f,'<i4',1)[0]; d=np.fromfile(f,np.uint8,n).tobytes(); assert np.fromfile(f,'<i4',1)[0]==n; return np.frombuffer(d,dt)
g,ngm,ns=rec('<i4'); b=rec('<f8').reshape(3,3); mill=rec('<i4').reshape(-1,3); rho=rec('<c16'); mag=rec('<c16'); print('gamma',g,'ngm',ngm,'nspin',ns)
V=(2*np.pi)**3/abs(np.linalg.det(b)); N=(128,240,128)
def real(c):
    a=np.zeros(N,complex); a[tuple((mill%np.array(N)).T)]=c; r=np.fft.ifftn(a)*np.prod(N); assert abs(r.imag).max()<1e-6*abs(r.real).max(); return r.real
r,m=real(rho),real(mag); dv=V/np.prod(N); print('volume %.2f bohr^3, electrons %.4f, net moment %.4f, absolute moment %.3f muB, |m| max %.3f'%(V,r.sum()*dv,m.sum()*dv,abs(m).sum()*dv,abs(m).max()))
np.save(sys.argv[2],m.astype(np.float32))
