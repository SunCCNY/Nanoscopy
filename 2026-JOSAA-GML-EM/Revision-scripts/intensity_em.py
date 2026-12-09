import sys, torch, time
sys.path.insert(0, r"G:\SMLM\Papers"); sys.path.insert(0, r"G:\SMLM\Papers\EM-GML\JOSAA\Simulation-Fig")
# <- change the two paths above to your actual paths: the folder containing SMLM_Lib and the folder containing Section_9_*_driver.py
import Section_9_3_driver as d3
from SMLM_Lib import SystemConfig, EmitterData, Noise, gauss2d_fisher_torch, gauss2d_frame_torch, gauss2d_em_batch_torch
torch.manual_seed(0)
th,Im,psf,cam,noise=d3.build_config(dtype=torch.float64)
th=th.double(); Im=Im.double(); M=th.shape[0]
N=1e6
nN=d3.scaled_noise(noise,N); nN=Noise(nN.b.double(),nN.mu.double(),nN.G.double())
em=EmitterData(xy=th.unsqueeze(0),Im=(N*Im).unsqueeze(0))
V=gauss2d_frame_torch(SystemConfig(em,psf,cam,nN))
nb=Noise(noise.b.double(),noise.mu.double(),noise.G.double())
sysc=SystemConfig(EmitterData(xy=th.unsqueeze(0),Im=Im.unsqueeze(0)),psf,cam,nb)
Fu=gauss2d_fisher_torch(sysc,'UA'); P=2*M
for frac in (0.0,0.10):
    t=time.time()
    sys_em=SystemConfig(EmitterData(xy=th.unsqueeze(0),Im=(N*Im*(1+frac)).unsqueeze(0)),psf,cam,nN)
    xy=gauss2d_em_batch_torch(V,th.unsqueeze(0).clone(),sys_em,GN='N',n_iter=2048,dtype=torch.float64)[0]
    d=(xy-th)
    pred=-torch.linalg.solve(Fu[:P,:P],Fu[:P,P:]@(frac*Im)).reshape(M,2)
    print(f"frac={frac}: EM rms bias={d.pow(2).sum(1).mean().sqrt():.2f} nm, linearized={pred.pow(2).sum(1).mean().sqrt():.2f} nm, rms(EM-pred)={(d-pred).pow(2).sum(1).mean().sqrt():.2f} nm, {time.time()-t:.0f}s",flush=True)
