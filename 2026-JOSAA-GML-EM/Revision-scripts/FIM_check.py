import sys, torch
sys.path.insert(0, r"G:\SMLM\Papers"); sys.path.insert(0, r"G:\SMLM\Papers\EM-GML\JOSAA\Simulation-Fig")
# <- change the two paths above to your actual paths: the folder containing SMLM_Lib and the folder containing Section_9_*_driver.py
sys.argv=['x']
import Section_9_3_driver as d3, Section_9_4_driver as d4, Section_9_5_driver as d5
from SMLM_Lib import SystemConfig, EmitterData, Noise, gauss2d_fisher_torch
# default dtype left at float32 so configurations match the drivers
def rep(name,F,theta=None):
    F=0.5*(F+F.T); lam=torch.linalg.eigvalsh(F)
    inv=torch.linalg.inv(F); pinv=torch.linalg.pinv(F)
    diff=(inv-pinv).abs().max().item()/pinv.abs().max().item()
    s=f"{name}: dim={F.shape[0]} lam_min={lam[0]:.3e} lam_max={lam[-1]:.3e} cond={lam[-1]/lam[0]:.3e} rel|inv-pinv|={diff:.1e} CRB_rmse={(inv.diagonal().sum()/(F.shape[0]/ (3 if 'Sec9.4' in name else 2))).sqrt():.3f} nm"
    if theta is not None:
        t=theta.double(); D=torch.cdist(t,t)+1e9*torch.eye(len(t)); s+=f" min_sep={D.min():.1f}"
    print(s,flush=True)
# 9.3
th,Im,psf,cam,noise=d3.build_config()
L1,tr,crlb,lam,V=d3.fisher_factor(th,Im,psf,cam,noise)
nb=Noise(noise.b.double(),noise.mu.double(),noise.G.double())
F=gauss2d_fisher_torch(SystemConfig(EmitterData(xy=th.double().unsqueeze(0),Im=Im.double().unsqueeze(0)),psf,cam,nb),'KA')
rep("Sec9.3 M=80 d=120",F,th)
# 9.5
for M in (1,2,4,8,16,32,48,80,120,160,200):
    try:
        th,Im,psf,cam,noise=d5.build_config(M=M)
    except Exception as e:
        print("9.5 M",M,"fail",e); continue
    nb=Noise(noise.b.double(),noise.mu.double(),noise.G.double())
    F=gauss2d_fisher_torch(SystemConfig(EmitterData(xy=th.double().unsqueeze(0),Im=Im.double().unsqueeze(0)),psf,cam,nb),'KA')
    rep(f"Sec9.5 M={M} d=100",F,th)
# 9.4
xyz,beta,psf,cam,noise=d4.build_config_3d()
from SMLM_Lib import astig3d_fisher_torch
for I in (1e5,1e6,1e7,1e8,1e9,1e10):
    Im=beta.double()*I
    nb=Noise(noise.b.double(),noise.mu.double(),noise.G.double())
    F=astig3d_fisher_torch(SystemConfig(EmitterData(xyz=xyz.double().unsqueeze(0),Im=Im.unsqueeze(0)),psf,cam,nb),'KA')
    rep(f"Sec9.4 M=40 d=250 I={I:.0e}",F,xyz)
