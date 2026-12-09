"""Forced photometry and local controls for one conditional Planet Nine orbit."""
from collections import defaultdict
import csv, hashlib, json, warnings
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import FITSFixedWarning, WCS
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.spatial import cKDTree

from orbit import HERE, orbit
warnings.filterwarnings('ignore',category=FITSFixedWarning)
ARCHIVE = json.loads((HERE/'exposures.json').read_text())
CAT = np.genfromtxt(HERE/'ps1-catalog.csv', delimiter=',', names=True, encoding='utf-8')
CAT_SKY = np.column_stack((CAT['raMean'],CAT['decMean']))
STATIONARY = (CAT['rMeanPSFMag'] > 9) & (CAT['rMeanPSFMag'] < 22)
COS = np.cos(np.deg2rad(13.525))
CAT_TREE = cKDTree(CAT_SKY[STATIONARY]*[COS,1]*3600)
OFFSETS=np.arange(-36.,36.01,0.5)
EAST,NORTH=np.meshgrid(OFFSETS,OFFSETS)
RADIUS=np.hypot(EAST,NORTH)
CENTER=len(OFFSETS)//2

def mad(x):
    return 1.4826*np.nanmedian(np.abs(x-np.nanmedian(x)))

def wcs_sample(img,wcs,ra,dec,order=1):
    px,py=wcs.world_to_pixel_values(ra,dec)
    return map_coordinates(img,[py,px],order=order,mode='constant',cval=np.nan)

def force(image,sigma):
    cleaned=np.nan_to_num(image-np.nanmedian(image))
    valid=np.isfinite(image)
    local=gaussian_filter(cleaned, sigma)
    bkg=gaussian_filter(cleaned, 4*sigma)
    axis=np.arange(-int(16*sigma+4),int(16*sigma+5))
    yy,xx=np.meshgrid(axis,axis)
    model=np.exp(-(xx**2+yy**2)/(2*sigma**2));model/=model.sum()
    response=(gaussian_filter(model,sigma)-gaussian_filter(model,4*sigma))[len(axis)//2,len(axis)//2]
    return np.where(gaussian_filter(valid.astype(float), 4*sigma)>.96,(local-bkg)/response,np.nan)

def image_measure(row):
    with fits.open(HERE/'fits'/f"{row['id']}.fits") as hdus:
        hdu=next(h for h in hdus if h.data is not None and h.data.ndim==2)
        data=np.asarray(hdu.data,float)
        header=hdu.header.copy()
    if np.isfinite(data).mean()<.25: raise ValueError('blank or insufficient detector coverage')
    wcs=WCS(header).celestial
    pixel=3600*np.sqrt(abs(np.linalg.det(wcs.pixel_scale_matrix)))
    survey,band=row['survey'],row['band']
    if survey=='ZTF':
        t=Time(float(header['OBSMJD'])+float(header['EXPTIME'])/172800,format='mjd',scale='utc')
        fwhm=float(header['SEEING'])*pixel
    else:
        t=Time(float(header['MJD-OBS'])+float(header['EXPTIME'])/172800,format='mjd',scale=header.get('TIMESYS','TAI').strip().lower())
        fwhm=float(header['CHIP.SEEING'])*0.25
    ra,dec=orbit(t.utc.jd)
    sigma=np.clip(fwhm/pixel/2.35482,.65,6.)
    filtered=force(data,sigma)
    # Empirically tie this specific filter/image to isolated PS1 field stars.
    mag=CAT[band+'MeanPSFMag']
    candidate=(mag>=15.5)&(mag<=19.5)&(abs((CAT_SKY[:,0]-ra)*COS)<.023)&(abs(CAT_SKY[:,1]-dec)<.023)
    stars=CAT_SKY[candidate]
    tree=cKDTree(CAT_SKY[(mag>9)&(mag<21.5)]*[COS,1]*3600)
    nearest=tree.query(stars*[COS,1]*3600,k=2)[0][:,1]
    observed=wcs_sample(filtered,wcs,stars[:,0],stars[:,1])
    good=(nearest>max(4.,2*fwhm)) & np.isfinite(observed) & (observed>0)
    calibrators=mag[candidate][good]+2.5*np.log10(observed[good])
    if len(calibrators)<3: raise ValueError('fewer than three isolated calibration stars')
    zp=float(np.median(calibrators)); scatter=float(mad(calibrators))
    if scatter>.30: raise ValueError('local calibration scatter exceeds 0.30 mag')
    out_ra=ra+EAST/(3600*np.cos(np.deg2rad(dec)))
    out_dec=dec+NORTH/3600
    coords=np.stack((out_ra*COS*3600,out_dec*3600),axis=-1)
    distances=CAT_TREE.query(coords)[0]
    original=wcs_sample(data,wcs,out_ra,out_dec)
    flux=wcs_sample(filtered,wcs,out_ra,out_dec)*10**((23.9-zp)/2.5)
    flux[distances<max(2.5,1.5*fwhm)]=np.nan
    noise=mad(flux[(RADIUS>8)&(RADIUS<32)])
    if not np.isfinite(noise) or noise<=0 or not np.isfinite(flux[CENTER,CENTER]): raise ValueError('masked prediction or insufficient local noise controls')
    result=dict(row,utc=t.utc.isot,ra_epoch=ra,dec_epoch=dec,image_fwhm=float(fwhm),calibrators=int(len(calibrators)),cal_rms=scatter,zero_point=zp,night=t.utc.isot[:10],target_flux=float(flux[CENTER,CENTER]),sigma_ujy=float(noise))
    result['sha256']=hashlib.sha256((HERE/'fits'/f"{row['id']}.fits").read_bytes()).hexdigest()
    return result,flux,original

def combined(maps,weights):
    data=np.asarray(maps)
    w=np.asarray(weights)[:,None,None]*np.isfinite(data)
    norm=w.sum(axis=0)
    flux=np.divide(np.nansum(w*data,axis=0),norm,out=np.full_like(norm,np.nan),where=norm>0)
    return flux,norm

def noise_controls(image,valid):
    vals=image[valid]
    return float(np.median(vals)),float(mad(vals))

def make_figure(results,groups):
    valid=[k for k in ('Pan-STARRS1 r','ZTF r','Pan-STARRS1 i','ZTF g','ZTF i') if k in groups]
    first=[x for x in results if x[0]['survey']=='Pan-STARRS1' and x[0]['band']=='r']
    last=[x for x in results if x[0]['survey']=='ZTF']
    examples=[(min(first,key=lambda x:x[0]['sigma_ujy']), 'Pan-STARRS1 r exposure'),
              (max(last,key=lambda x:x[0]['utc']), 'Latest usable ZTF exposure')]
    fig,ax=plt.subplots(2,2,figsize=(10,8.3),layout='constrained')
    for axis,(example,label) in zip(ax[0],examples,strict=True):
        row,_,im=example
        floor=np.nanmedian(im); sigma=mad(im)
        axis.imshow(np.arcsinh((im-floor)/sigma), origin='lower',extent=(-36,36,-36,36),cmap='gray',vmin=-1.1,vmax=4.4,interpolation='none')
        axis.set_title(f"{label}\n{row['utc'][:10]} UTC",fontsize=11)
    for axis,key in zip(ax[1],valid[:2],strict=True):
        stats,map_=groups[key]
        plot=axis.imshow(map_,origin='lower',extent=(-36,36,-36,36),cmap='RdBu_r',vmin=-4,vmax=4,interpolation='none')
        axis.set_title(f"{key} on the modelled track\n{stats['images']} exposures, {stats['nights']} UTC dates",fontsize=11)
        fig.colorbar(plot,ax=axis,shrink=.72,label='Local-noise units')
    for axis in ax.ravel():
        axis.add_patch(plt.Circle((0,0),3,fill=False,color='#e75579',lw=1.5))
        axis.set(xlim=(36,-36),xlabel='East offset [arcsec]',ylabel='North offset [arcsec]')
    fig.suptitle('Archival images along the representative Planet Nine orbit',fontsize=15)
    fig.savefig(HERE/'archival-imaging.webp',dpi=134)
    plt.close(fig)

def main():
    results=[]; rejected=[]
    for row in ARCHIVE:
        if row['state']!='downloaded': continue
        try: results.append(image_measure(row))
        except (ValueError,KeyError,IndexError) as exc: rejected.append({'id':row['id'],'reason':str(exc)})
    bands=defaultdict(list)
    for result in results: bands[result[0]['survey']+' '+result[0]['band']].append(result)
    output={}
    rendered={}
    for key,items in bands.items():
        items.sort(key=lambda x:x[0]['utc'])
        dates=sorted({row['night'] for row,_,_ in items})
        if len(dates)<2: continue
        w=[1/x[0]['sigma_ujy']**2 for x in items]
        stack,norm=combined([x[1] for x in items],w)
        eligible=(RADIUS>=8)&(RADIUS<=31)&(norm>=.85*norm[CENTER,CENTER])
        control_grid=(np.indices(stack.shape)%6==CENTER%6).all(axis=0)
        controls=eligible&control_grid
        bias,noise=noise_controls(stack,controls)
        central=float((stack[CENTER,CENTER]-bias)/noise)
        half=[]
        for parity in (0,1):
            nightset=set(dates[parity::2]); idx=[i for i,(row,*_) in enumerate(items) if row['night'] in nightset]
            split,norm_=combined([items[i][1] for i in idx],[w[i] for i in idx])
            good=controls&(norm_>=.8*norm_[CENTER,CENTER])
            mid,dev=noise_controls(split,good)
            half.append(float((split[CENTER,CENTER]-mid)/dev))
        magnitudes=[21,21.5,22,22.5,23,23.4,24]
        # In this linear estimator a matched injected PSF adds its flux to the recovered local-control statistic.
        recovered={str(m):float(np.mean(stack[controls]-bias+10**((23.9-m)/2.5)>=5*noise)) for m in magnitudes}
        datespan=[dates[0],dates[-1]]
        stats=dict(images=len(items),nights=len(dates),dates=datespan,control_positions=int(controls.sum()),target_snr=central,split_snr=half,local_5sigma_mag=float(23.9-2.5*np.log10(5*noise)),local_sigma_ujy=float(noise),ideal_psf_recovery_fraction=recovered)
        output[key]=stats
        rendered[key]=(stats,(stack-bias)/noise)
    if 'Pan-STARRS1 r' in rendered and 'ZTF r' in rendered: make_figure(results,rendered)
    product=dict(archive_download_count=sum(x['state']=='downloaded' for x in ARCHIVE),attempted=len(ARCHIVE),exposures=[x[0] for x in results],rejected=rejected,groups=output)
    (HERE/'results.json').write_text(json.dumps(product,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:product[k] for k in ('attempted','archive_download_count','groups')},indent=2))
    print('Rejected:',len(rejected),dict(__import__('collections').Counter(x['reason'] for x in rejected)))

if __name__=='__main__':
    main()
