import sys, torch, math
sys.path.insert(0, r"G:\SMLM\Papers"); sys.path.insert(0, r"G:\SMLM\Papers\EM-GML\JOSAA\Simulation-Fig")
# <- change the two paths above to your actual paths: the folder containing SMLM_Lib and the folder containing Section_9_*_driver.py
import Section_9_5_driver as d5
from SMLM_Lib import SystemConfig, EmitterData, Noise, gauss2d_frame_torch, gauss2d_em_batch_torch
n_mc=20
for (bl,br,gl,gr,lab) in [(4.0,6.0,2.0,4.0,"standard b(k)=400-600,G(k)=200-400"),(0.04,0.06,0.02,0.04,"low b(k)=4-6,G(k)=2-4")]:
  for (I0,I1,ilab) in [(250000.,350000.,"~3000 ph/emitter"),(25000.,35000.,"~300 ph/emitter")]:
    for M in (16,):
        torch.manual_seed(0)
        th,Im,psf,cam,noise=d5.build_config(M=M,b_range=(bl,br),G_range=(gl,gr),Imin=I0,Imax=I1)
        L1,tr=d5.fisher_factor(th,Im,psf,cam,noise); crb=math.sqrt(tr/M)
        em=EmitterData(xy=th.unsqueeze(0).expand(n_mc,M,2).contiguous(),Im=Im.unsqueeze(0).expand(n_mc,M).contiguous())
        Vpg=gauss2d_frame_torch(SystemConfig(em,psf,cam,noise))
        npo=Noise(b=noise.b+noise.G,mu=0*noise.G,G=0*noise.G)
        Vpo=gauss2d_frame_torch(SystemConfig(em,psf,cam,npo))
        sys_em=SystemConfig(EmitterData(xy=th.unsqueeze(0),Im=Im.unsqueeze(0)),psf,cam,noise)
        g=torch.Generator().manual_seed(7); xyi=th.unsqueeze(0)+25*(2*torch.rand(n_mc,M,2,generator=g)-1)
        r={}
        for k,V in (("PG",Vpg),("Poisson",Vpo)):
            xy=gauss2d_em_batch_torch(V,xyi.clone(),sys_em,GN='N',n_iter=2048,dtype=torch.float64).to(th.dtype)
            r[k]=((xy-th).pow(2).sum(-1).mean()).sqrt().item()
        print(f"{lab}; {ilab}; M={M}: CRB={crb:.2f}  EM-GML on Poisson-Gaussian frames={r['PG']:.2f}  on Poisson working-model frames={r['Poisson']:.2f} nm",flush=True)
