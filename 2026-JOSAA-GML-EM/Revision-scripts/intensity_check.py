import sys, torch
sys.path.insert(0, r"G:\SMLM\Papers"); sys.path.insert(0, r"G:\SMLM\Papers\EM-GML\JOSAA\Simulation-Fig")
# <- change the two paths above to your actual paths: the folder containing SMLM_Lib and the folder containing Section_9_*_driver.py
import Section_9_3_driver as d3, Section_9_5_driver as d5
from SMLM_Lib import SystemConfig, EmitterData, Noise, gauss2d_fisher_torch
# default dtype left at float32 so configurations match the drivers
def run(name, th, Im, psf, cam, noise):
    nb=Noise(noise.b.double(),noise.mu.double(),noise.G.double())
    sysc=SystemConfig(EmitterData(xy=th.double().unsqueeze(0),Im=Im.double().unsqueeze(0)),psf,cam,nb)
    Fk=gauss2d_fisher_torch(sysc,'KA'); Fu=gauss2d_fisher_torch(sysc,'UA')
    M=th.shape[0]; P=2*M
    crb_k=(torch.linalg.inv(Fk).diagonal().sum()/M).sqrt()
    crb_u=(torch.linalg.inv(Fu)[:P,:P].diagonal().sum()/M).sqrt()
    F11=Fu[:P,:P]; F12=Fu[:P,P:]
    print(f"{name}: max|Fk-F11|/max={((Fk-F11).abs().max()/Fk.abs().max()).item():.1e}  CRB known={crb_k:.2f} nm unknown={crb_u:.2f} nm")
    Imd=Im.double()
    for frac in (0.05,0.10,0.20):
        # common scale error
        dI=frac*Imd
        b=-torch.linalg.solve(F11,F12@dI)
        r_c=(b.reshape(M,2).pow(2).sum(1).mean()).sqrt()
        # random +-frac uniform errors, average over draws
        g=torch.Generator().manual_seed(1); rs=[]
        for _ in range(200):
            e=(2*torch.rand(M,generator=g)-1)*frac*Imd
            bb=-torch.linalg.solve(F11,F12@e); rs.append(bb.reshape(M,2).pow(2).sum(1).mean())
        r_r=torch.stack(rs).mean().sqrt()
        print(f"   intensity error {int(frac*100)}%: rms position bias common-scale={r_c:.2f} nm, random-per-emitter={r_r:.2f} nm")
th,Im,psf,cam,noise=d3.build_config(); run("Sec5.3 M=80 d=120",th,Im,psf,cam,noise)
for M in (1,16,48,80):
    th,Im,psf,cam,noise=d5.build_config(M=M); run(f"Sec5.5 M={M} d=100",th,Im,psf,cam,noise)
