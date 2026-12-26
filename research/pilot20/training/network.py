"""A compact U-Net for binary semantic segmentation of lymphocyte nuclear area."""
import os, time, csv, json
from pathlib import Path
import cv2, numpy as np, torch
from torch import nn
from torch.nn import functional as F
torch.set_num_threads(6)
torch.set_num_interop_threads(1)
cv2.setNumThreads(1)
SEED=2407
class Block(nn.Sequential):
    def __init__(self, a, b):
        super().__init__(nn.Conv2d(a,b,3,padding=1,bias=False),nn.BatchNorm2d(b),nn.ReLU(),
                         nn.Conv2d(b,b,3,padding=1,bias=False),nn.BatchNorm2d(b),nn.ReLU())
class Net(nn.Module):
    def __init__(self):
        super().__init__()
        self.down=nn.ModuleList([Block(3,8),Block(8,16),Block(16,32),Block(32,48)])
        self.up=nn.ModuleList([Block(80,32),Block(48,16),Block(24,8)])
        self.score=nn.Conv2d(8,1,1)
    def forward(self,x):
        skips=[]
        for layer in self.down[:-1]:
            x=layer(x)
            skips.append(x)
            x=F.max_pool2d(x,2)
        x=self.down[-1](x)
        for skip,layer in zip(skips[::-1],self.up):
            x=layer(torch.cat((F.interpolate(x,scale_factor=2,mode='nearest'),skip),1))
        return self.score(x)[:,0]

def preprocess(im):
    # Full field statistics are computed independently, without masks.
    m,s=cv2.meanStdDev(im)
    return (im.astype(np.float32)-m.astype('f').ravel())/np.maximum(s.astype('f').ravel(),10)
def tensor(x):
    return torch.from_numpy(np.asarray(x)).permute(0,3,1,2)
def batches(rows,rng,bs=12,w=128):
    while True:
        x,y=[],[]
        for i in rng.integers(0,len(rows),size=bs):
            im,mask,m,s=rows[i]
            h,b=mask.shape
            r,c=rng.integers(0,(h-w+1,b-w+1))
            sl=np.s_[r:r+w,c:c+w]
            patch=(im[sl].astype('f')-m)/s
            patch=patch*rng.uniform(.85,1.15,(1,1,3)).astype('f')+rng.uniform(-.2,.2,(1,1,3)).astype('f')
            k=rng.integers(4)
            a,t=np.rot90(patch,k),np.rot90(mask[sl],k)
            if rng.random()<.5:a,t=a[:,::-1],t[:,::-1]
            x.append(a)
            y.append(t)
        yield tensor(x),torch.from_numpy(np.asarray(y,dtype='f'))

def readrow(name):
    d=np.load('cache/'+name+'.npy',mmap_mode='r')
    return d[:,:,:3],d[:,:,3]
def train(steps=1800):
    torch.manual_seed(SEED)
    rng=np.random.default_rng(SEED)
    rows=[]
    for rec in csv.DictReader(open('manifest.csv')):
        if rec['split']=='train':
            im,y=readrow(rec['name'])
            im,y=im.copy(),y.copy()
            m,s=cv2.meanStdDev(im)
            rows.append((im,y,m.ravel().astype('f'),np.maximum(s.ravel().astype('f'),10)))
    print('train images',len(rows))
    seq=batches(rows,rng)
    model=Net().to(memory_format=torch.channels_last)
    print('parameters',sum(v.numel() for v in model.parameters()))
    opt=torch.optim.AdamW(model.parameters(),lr=.002,weight_decay=.0001)
    decay=torch.optim.lr_scheduler.CosineAnnealingLR(opt,steps,eta_min=.0001)
    start=time.time()
    trace=[]
    for step in range(1,steps+1):
        x,y=next(seq)
        opt.zero_grad(set_to_none=True)
        logits=model(x)
        p=logits.sigmoid()
        dice=(2*(p*y).sum()+1)/(p.sum()+y.sum()+1)
        bce=F.binary_cross_entropy_with_logits(logits,y,pos_weight=torch.tensor(5.))
        loss=bce+1-dice
        loss.backward()
        opt.step()
        decay.step()
        trace.append([step,loss.item(),dice.item()])
        if step in [1,10] or step%100==0:
            print('step',step,'mean loss and soft Dice',np.mean(trace[-100:],0)[1:],'elapsed',round(time.time()-start,1),flush=True)
        if step in (600,1200,steps):
            torch.save(model.state_dict(),f'network_{step}.pt')
            np.savetxt('trace.csv',trace,header='step,loss,soft_dice',comments='',delimiter=',',fmt=['%i','%.7f','%.7f'])
if __name__=='__main__':train()
