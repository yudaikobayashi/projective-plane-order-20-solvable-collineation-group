# fftcheck.py — second, differently built check for Hb = Z20 (numpy + FFT correlations, no meet-in-the-middle, no normalization).
# For each K-orbit representative (from r_z20_kreps.txt): all 2^20 lifts of each row by brute force, the self equation via FFT,
# then the cross equations between all pairs of valid rows via FFT. Z20 = exponents mod 20, z = 10, coset k = {k, k+10}.
import psutil; psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
import numpy as np, sys
N=20; z=10
def target(ty):
    t=np.full(N,5.0)
    t[0]-=5; t[z]-=5
    if ty==0: t[0]+=20
    if ty==2: t[:]=5
    return t
def corr(X,Y):  # sum_j X_j^-1 Y_j coefficient at h = sum_x X[x] Y[x+h]  -> ifft(conj(fft X) * fft Y)
    return np.real(np.fft.ifft(np.conj(np.fft.fft(X,axis=-1))*np.fft.fft(Y,axis=-1),axis=-1))
reps=[list(map(int,l.split())) for l in open("r_z20_kreps.txt") if not l.startswith("#")]
bits=((np.arange(1<<10)[:,None]>>np.arange(10)[None,:])&1)   # 1024 x 10
out=open("fftcheck.log","w")
for rep in reps:
    r,osz,A,B,C,D=rep
    comp=lambda m: (~m)&1023
    t=[[A,comp(A),B,comp(B)],[comp(A),A,comp(B),B],[C,comp(C),D,comp(D)],[comp(C),C,comp(D),D]]
    rows=[]
    for i in range(4):
        # half (cells 0,1): the 10 K-elements in order k=0..9 belong to cell 0 or 1; lift bit b_k: element k or k+10
        def halfvecs(m0):
            V=np.zeros((1024,2,N))
            for k in range(10):
                cell=0 if (m0>>k)&1 else 1
                h=k+10*bits[:,k]
                V[np.arange(1024),cell,h]=1
            return V
        L=halfvecs(t[i][0]); R=halfvecs(t[i][2])
        assert all(((t[i][0]^t[i][1])==1023, (t[i][2]^t[i][3])==1023))
        aL=corr(L,L).sum(axis=1); aR=corr(R,R).sum(axis=1)
        T=target(0)
        # brute force all 2^20: aL[b1]+aR[b2]==T
        good=[]
        for b1 in range(1024):
            ok=np.all(np.abs(aL[b1][None,:]+aR-T[None,:])<1e-6,axis=1)
            for b2 in np.nonzero(ok)[0]: good.append(np.concatenate([L[b1],R[b2]],axis=0))   # 4 x N
        rows.append(np.array(good))
    msg=f"rep {r}: valid lifts per row {[len(x) for x in rows]}"
    pc={}
    for i in range(4):
        for i2 in range(i+1,4):
            ty=1 if i//2==i2//2 else 2
            X=rows[i]; Y=rows[i2]; T=target(ty); cnt=0
            FX=np.conj(np.fft.fft(X,axis=-1)); FY=np.fft.fft(Y,axis=-1)
            for a in range(len(X)):
                S=np.real(np.fft.ifft((FX[a][None,:,:]*FY).sum(axis=1),axis=-1))
                cnt+=int(np.all(np.abs(S-T[None,:])<1e-6,axis=1).sum())
            pc[f"{i+1}-{i2+1}"]=cnt
    msg+=f" compatible pairs {pc}"
    print(msg); out.write(msg+"\n"); out.flush()
