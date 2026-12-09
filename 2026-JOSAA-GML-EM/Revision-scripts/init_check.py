import sys, torch, time, math
sys.path.insert(0, r"G:\SMLM\Papers"); sys.path.insert(0, r"G:\SMLM\Papers\EM-GML\JOSAA\Simulation-Fig")
# <- change the two paths above to your actual paths: the folder containing SMLM_Lib and the folder containing Section_9_*_driver.py
import Section_9_5_driver as d5
from SMLM_Lib import SystemConfig, EmitterData, gauss2d_frame_torch, gauss2d_em_batch_torch
Ms=[int(a) for a in sys.argv[1].split(',')]; halves=[float(a) for a in sys.argv[2].split(',')]
n_mc=int(sys.argv[3]) if len(sys.argv)>3 else 20
for M in Ms:
    torch.manual_seed(0)
    th,Im,psf,cam,noise=d5.build_config(M=M)
    L1,tr=d5.fisher_factor(th,Im,psf,cam,noise)
    em=EmitterData(xy=th.unsqueeze(0).expand(n_mc,M,2).contiguous(),Im=Im.unsqueeze(0).expand(n_mc,M).contiguous())
    V=gauss2d_frame_torch(SystemConfig(em,psf,cam,noise))
    sys_em=SystemConfig(EmitterData(xy=th.unsqueeze(0),Im=Im.unsqueeze(0)),psf,cam,noise)
    out=[]
    for h in halves:
        t=time.time()
        g=torch.Generator().manual_seed(123)
        xyi=th.unsqueeze(0)+h*(2*torch.rand(n_mc,M,2,generator=g,dtype=th.dtype)-1)
        xy=gauss2d_em_batch_torch(V,xyi,sys_em,GN='N',n_iter=2048,dtype=torch.float64).to(th.dtype)
        r=((xy-th).pow(2).sum(-1).mean()).sqrt().item()
        # fraction of emitters ending > 50 nm from truth
        far=((xy-th).pow(2).sum(-1).sqrt()>50).double().mean().item()
        out.append(f"h={h:g}: RMSE={r:.2f} far>50nm={far*100:.1f}% ({time.time()-t:.0f}s)")
    print(f"M={M} CRB={math.sqrt(tr/M):.2f} | "+" | ".join(out),flush=True)
