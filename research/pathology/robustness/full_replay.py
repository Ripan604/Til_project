"""Optional WSI replay. Requires private caches and authorised weights, no network.

Replays the grid and all acceptance decisions. Reapplies the two frozen models
to all 48 accepted fields of each slide. Outputs aggregate counts only.
"""
from pathlib import Path
import argparse, csv, collections, hashlib, json, sys, warnings
import numpy as np

HERE=Path(__file__).resolve().parent
def records(file):
    with file.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def digest(file,alg="sha256"):
    h=hashlib.new(alg)
    with file.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):h.update(b)
    return h.hexdigest()

def audit(root,target):
    import torch,torchvision
    torch.backends.cudnn.allow_tf32=False
    torch.backends.cuda.matmul.allow_tf32=False
    torch.backends.cudnn.deterministic=True
    torch.backends.cudnn.benchmark=False
    torch.set_num_threads(2)
    device='cuda' if torch.cuda.is_available() else 'cpu'
    print('Device', device, torch.__version__)
    library=root/"lib" if (root/"lib").is_dir() else root.parent/"extension/vision"
    sys.path[:0]=[str(library/"cache/packages"),str(library),str(root.parent/"histology")]
    pt=root/"network_1800.pt"
    if not pt.exists():pt=root.parent/"histology/network_1800.pt"
    assert digest(pt)=="5eb8be80f752c6a5d4ecff1a08ee7df808234a973f5fecafad73d4d5fd0c32e7"
    for f in ["hovernet_fast-pannuke.pth","hovernet.py","utils.py"]:
        if not (library/"cache"/f).exists():raise SystemExit("Populate all original caches before replay.")
    import network,models,openslide,cv2,torch
    unet=network.Net()
    unet.load_state_dict(torch.load(pt,map_location="cpu",weights_only=True))
    unet.eval()
    models.device=device
    unet.to(device)
    hover=models.cell_model().to(device)
    torch.set_num_threads(2)
    items=json.loads((root/"cache/local_only.json").read_bytes())
    mark=hashlib.sha256("\n".join(d["md5sum"] for d in items).encode()).hexdigest()
    assert mark==(root/"frame.sha256").read_text().strip()
    slides=records(root/"results/slides.csv")
    fields=records(root/"results/fields.csv")
    assert len(items)==len(slides)==20 and len(fields)==960
    totals=collections.Counter(slides=0,positions=0,accepted=0,model_fields=0,model_slides=0,
                              counts_matching=0,unet_matching=0,oversampled_slides=0,
                              objective_20x=0,objective_40x=0,objective_unknown_or_other=0,
                              invalid_centroids=0,opaque_pixel_failures=0,mask_instances_without_info=0)
    for ix,(item,row) in enumerate(zip(items,slides),1):
        label=f"S{ix:02}"
        assert row["code"]==label
        expected=[r for r in fields if r["code"]==label]
        f=root/"cache"/(label+".svs")
        if not f.exists():f=root.parent/"extension/slides/cache"/(item["file_name"].split(".")[0]+".svs")
        assert f.stat().st_size==item["file_size"] and digest(f,"md5")==item["md5sum"]
        totals["slides"]+=1
        xy=[]
        rgb_fields=[]
        narrow_fields=[]
        with openslide.OpenSlide(str(f)) as w:
            W,H=w.dimensions
            if "width" in row:assert (W,H)==(int(row["width"]),int(row["height"]))
            ax,ay=[float(w.properties["openslide.mpp-"+key]) for key in "xy"]
            assert np.isclose([ax,ay],[float(row["mpp_x"]),float(row["mpp_y"])],rtol=1e-10,atol=1e-12).all()
            power=w.properties.get("openslide.objective-power","")
            if power in ("20","20.0"):totals["objective_20x"]+=1
            elif power in ("40","40.0"):totals["objective_40x"]+=1
            else:totals["objective_unknown_or_other"]+=1
            side=int(row["side_px"])
            assert side==4*round(32/ax)
            assert row["hover_upsampled"]==str(side//2<256)
            totals["oversampled_slides"]+=int(side//2<256)
            nx=W//side
            grid=np.random.Generator(np.random.PCG64(26122600+ix)).permutation(nx*(H//side))
            for examined,cell in enumerate(grid,1):
                yy,xx=divmod(int(cell),nx)
                x,y=xx*side,yy*side
                rgba=np.asarray(w.read_region((x,y),0,(side,side)))
                native=rgba[:,:,:3].copy()
                if not np.all(rgba[:,:,3]==255):totals["opaque_pixel_failures"]+=1
                tile=cv2.resize(native,(256,256),interpolation=cv2.INTER_AREA if side>=256 else cv2.INTER_LINEAR)
                fg=(tile<215).any(axis=2)
                counts=[np.count_nonzero(fg),np.count_nonzero(fg[96:-96,96:-96])]
                if 10*counts[0]<7*256**2 or 10*counts[1]<7*64**2:continue
                j=len(xy)
                ref=expected[j]
                assert int(ref["field"])==j+1
                assert np.allclose([counts[0]/65536,counts[1]/4096],[float(ref["coverage"]),float(ref["core_coverage"])],rtol=0,atol=1e-12)
                assert np.isclose(float(ref["area_mm2"]),(ax*side/4000)*(ay*side/4000),rtol=0,atol=1e-13)
                xy.append((x,y))
                if j<48:
                    rgb_fields.append(tile)
                    half=native[side//4:3*side//4,side//4:3*side//4]
                    narrow_fields.append(cv2.resize(half,(256,256),interpolation=cv2.INTER_LINEAR if side//2<256 else cv2.INTER_AREA))
                if len(xy)==48:break
            assert examined==int(row["examined"]) and len(set(xy))==len(expected)==48
            totals["positions"]+=examined
            totals["accepted"]+=len(xy)
        with np.load(root/"cache"/f"view{ix:02}.npz",allow_pickle=False) as data:
            assert np.array_equal(xy,data["xy"])
            assert np.array_equal(np.stack(narrow_fields[:4]),data["vis"][:,:,:256,:])
        for i in range(0,48,4):
            x=torch.from_numpy(np.stack([network.preprocess(x) for x in rgb_fields[i:i+4]])).permute(0,3,1,2)
            with torch.inference_mode():
                masks=(torch.sigmoid(unet(x.to(device)))>=0.80)[:,96:160,96:160].sum((1,2)).cpu().numpy()
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore",message="Only one label was provided.*")
                predictions=models.cells(hover,np.stack(narrow_fields[i:i+4]))
            assert len(predictions)==4
            for j,(instances,info) in enumerate(predictions):
                ref=expected[i+j]
                assert instances.shape==(164,164)
                totals["mask_instances_without_info"]+=len(set(np.unique(instances))-{0}-set(info))
                inside=[]
                for k,record in info.items():
                    y,x=np.where(instances==k)
                    cx,cy=record["centroid"]
                    if not (np.isclose(x.mean(),cx) and np.isclose(y.mean(),cy)):totals["invalid_centroids"]+=1
                    if 64<=cx+46<192 and 64<=cy+46<192:inside.append(record["type"])
                totals["absolute_count_change"]+=abs(len(inside)-int(ref["nuclei"]))
                totals["absolute_type2_change"]+=abs(inside.count(2)-int(ref["inflammatory"]))
                totals["absolute_pixel_change"]+=abs(int(masks[j])-int(ref["unet_positive_pixels"]))
                totals["counts_matching"]+=int(len(inside)==int(ref["nuclei"]) and inside.count(2)==int(ref["inflammatory"]))
                totals["unet_matching"]+=int(masks[j]==int(ref["unet_positive_pixels"]))
                totals["model_fields"]+=1
        totals["model_slides"]+=1
        print("Completed",ix,"of 20 slide checks",flush=True)
    txt=json.dumps(dict(totals),indent=2,sort_keys=True)+"\n"
    target.parent.mkdir(parents=True,exist_ok=True)
    target.write_text(txt,encoding="utf8",newline="\n")
    print(txt)
    assert totals["model_fields"]==960
    assert totals["invalid_centroids"]==0

if __name__=="__main__":
    if not __debug__:raise SystemExit("Enable assertions.")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot",type=Path,default=HERE.parents[1]/"pilot20")
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    audit(args.pilot.resolve(),args.out.resolve())
