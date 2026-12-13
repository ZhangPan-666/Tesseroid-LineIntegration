"""Audit the standard RTT3 cluster results and the magnetic map conversions.

Run after PlotRunTimeTest3Magnetic.m. Does not rewrite ResultM.dat, the
magnetization model, or physical field/gradient arrays. Requires numpy,
mpmath and Pillow. The SI conversion is conditional on input M in A/m and
the north/east/outward source basis; upstream model conventions are NOT
certified by this audit.
"""
import csv
import os
import hashlib
import json
import struct
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from mpmath import mp
from PIL import Image

HERE=Path(__file__).resolve().parent
RESULTS=HERE/'Results_RT3'
PARAMETERS=HERE/'MSIM.ForPar'
ORIGINAL=Path(os.environ['TLI_REFERENCE_ROOT'])


def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return dict(path=str(path),bytes=path.stat().st_size,sha256=h.hexdigest())


def read_result(path,vector=False):
    with path.open('rb') as f:
        n=struct.unpack('<i',f.read(4))[0]
        data=np.fromfile(f,dtype='<f8')
    assert n==241001 and data.size==13*n
    names=['Longitude','Latitude','Radius','V','Vx','Vy','Vz','Vxx','Vxy','Vyy','Vzx','Vzy','Vzz']
    result=dict(zip(names,data.reshape(13,n)))
    for name,v in result.items():
        if vector and name in ('V','Vxx','Vxy','Vyy','Vzx','Vzy','Vzz'):
            assert np.isnan(v).all()
        else:
            assert np.isfinite(v).all()
    assert np.unique(result['Longitude']).size==401
    assert np.unique(result['Latitude']).size==601
    assert np.all(result['Radius']==6386.2)
    return n,result


def read_parameters(path):
    with path.open('rb') as f:
        header=np.fromfile(f,dtype='<f8',count=8)
        nlon,nlat=np.fromfile(f,dtype='<i4',count=2)
        cells=int(nlon)*int(nlat)
        fields=np.fromfile(f,dtype='<f8',count=5*cells).reshape(5,cells)
        n=int(np.fromfile(f,dtype='<i4',count=1)[0])
        coordinates=np.fromfile(f,dtype='<f8')
    assert (nlon,nlat)==(1440,720) and n==241001 and coordinates.size==3*n
    return header,fields,coordinates.reshape(3,n)


def point_dipole_test():
    """Synthetic sphere/point-dipole unit and sign test, independent of inputs."""
    mp.dps=60
    m=[mp.mpf('1.1'),mp.mpf('-.7'),mp.mpf('2.3')]
    x=[mp.mpf(5),mp.mpf(4),mp.mpf(7)] # km, outside a 2-km sphere
    vol=4*mp.pi/3*2**3
    norm=lambda v:mp.sqrt(mp.fsum(a*a for a in v))
    def integral(xx,yy,zz):return vol/norm([xx,yy,zz])
    q=mp.fsum(m[k]*mp.diff(integral,tuple(x),tuple(int(i==k) for i in range(3))) for k in range(3))
    q_i=[mp.fsum(m[k]*mp.diff(integral,tuple(x),tuple(int(j==k)+int(j==i) for j in range(3))) for k in range(3)) for i in range(3)]
    q_ij=[[mp.fsum(m[k]*mp.diff(integral,tuple(x),tuple(int(t==k)+int(t==i)+int(t==j) for t in range(3))) for k in range(3)) for j in range(3)] for i in range(3)]
    xs=[1000*a for a in x];volume_si=vol*1000**3;moment=[volume_si*a for a in m]
    radius=norm(xs);dot=mp.fsum(a*b for a,b in zip(moment,xs));constant=mp.mpf('1e-7')
    exact_u=constant*dot/radius**3 # tesla metre
    exact_b=[constant*(3*xs[i]*dot/radius**5-moment[i]/radius**3) for i in range(3)]
    exact_g=[[constant*(3*int(i==j)*dot/radius**5+3*(xs[i]*moment[j]+xs[j]*moment[i])/radius**5-15*xs[i]*xs[j]*dot/radius**7) for j in range(3)] for i in range(3)]
    scalar_error=abs(mp.mpf('-.1')*q-exact_u*1000)/abs(exact_u*1000)
    field_error=max(abs(100*q_i[i]-exact_b[i]*mp.mpf('1e9'))/max(1,abs(exact_b[i]*mp.mpf('1e9'))) for i in range(3))
    gradient_error=max(abs(100*q_ij[i][j]-exact_g[i][j]*mp.mpf('1e12'))/max(1,abs(exact_g[i][j]*mp.mpf('1e12'))) for i in range(3) for j in range(3))
    assert max(scalar_error,field_error,gradient_error)<mp.mpf('1e-50')
    return dict(model='Uniformly magnetized sphere, a=2 km, M=(1.1,-0.7,2.3) A/m; P=(5,4,7) km',
                reference='Exterior dipole scalar potential, field and gradient in SI; B=-grad U',
                maximum_relative_or_scaled_difference=mp.nstr(max(scalar_error,field_error,gradient_error),15),
                result='PASS: scalar -0.1 mT m, field +100 nT, gradient +100 pT/m')


def trace_tables(r,case):
    lon,lat=r['Longitude'],r['Latitude']
    assert np.array_equal(lon,np.repeat(np.unique(lon),601))
    assert np.array_equal(lat,np.tile(np.unique(lat),401))
    xx,yy,zz=r['Vxx'],r['Vyy'],r['Vzz']
    trace=xx+yy+zz
    scale=abs(xx)+abs(yy)+abs(zz)
    assert np.all(scale>0)
    absolute,ratio=100*abs(trace),abs(trace)/scale
    label='TLI-MMSI_'+case['job_id']
    stats=RESULTS/'magnetic_trace_statistics.csv'
    peaks=RESULTS/'magnetic_trace_peak.csv'
    with stats.open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('dataset result_sha256 metric unit n p50 p90 p95 p99 p99_9 p99_99 maximum mean rms peak_lon_deg peak_lat_deg'.split())
        for name,unit,a in [('absolute_trace','pT/m',absolute),('trace_to_sum_abs_diagonal','1',ratio)]:
            i=a.argmax()
            q=np.quantile(a,[.5,.9,.95,.99,.999,.9999])
            w.writerow([label,case['sha256'],name,unit,a.size,*q,a[i],a.mean(),np.sqrt(np.mean(a*a)),lon[i],lat[i]])
    counts=[np.count_nonzero(absolute>t) for t in (.001,.01,.1)]
    with peaks.open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('dataset point_one_based lon_deg lat_deg r_km Bxx_pT_per_m Byy_pT_per_m Bzz_pT_per_m signed_trace_pT_per_m normalized_absolute_trace neighbors_max_abs_trace_pT_per_m count_above_0_001 count_above_0_01 count_above_0_1'.split())
        historical,=np.flatnonzero((abs(lon-143.9)<1e-10)&(abs(lat-24)<1e-10))
        grid=np.pad(absolute.reshape(401,601),1,constant_values=0.)
        for i in dict.fromkeys([absolute.argmax(),historical]):
            u,v=divmod(i,601)
            adjacent=np.delete(grid[u:u+3,v:v+3],4)
            w.writerow([label,i+1,lon[i],lat[i],r['Radius'][i],100*xx[i],100*yy[i],100*zz[i],
                        100*trace[i],ratio[i],adjacent.max(),*counts])
    return stats,peaks


def main():
    package=HERE/'Cluster_RT3.sha256'
    assert 'package_sha256='+digest(package)['sha256'] in (RESULTS/'RunConfig.txt').read_text().splitlines()
    for line in package.read_text().splitlines():
        sha,name=line.split('  ')
        assert digest(HERE/name)['sha256']==sha
    with (RESULTS/'RuntimeSummary.csv').open(newline='') as f:
        cases=list(csv.DictReader(f))
    assert [c['mode'] for c in cases]==['all10','vector']
    job=cases[0]['job_id']
    full=RESULTS/'ResultM.dat'
    vector=RESULTS/'ResultVectorM.dat'
    for case,path in zip(cases,(full,vector)):
        assert case['status']=='OK' and case['job_id']==job and HERE/case['output']==path
        assert digest(path)['sha256']==case['sha256']
    n,r=read_result(full)
    _,v=read_result(vector,vector=True)
    header,parameters,coordinates=read_parameters(PARAMETERS)
    for result in (r,v):
        assert np.array_equal(coordinates,np.vstack([result['Longitude'],result['Latitude'],result['Radius']]))
    differences={k:float(np.max(np.abs(r[k]-v[k]))*100) for k in ('Vx','Vy','Vz')}
    modelpath=ORIGINAL/'Applications/Magnetic/7-VIMModel.dat'
    model=np.loadtxt(modelpath,delimiter=',')
    assert model.shape==(1036800,9)
    # MSIM arrays are upper radius, lower radius, Mx, My, Mz.
    delta=np.max(np.abs(parameters-model[:,[5,4,6,7,8]].T),axis=1)
    assert np.max(delta)<mp.mpf('1e-9')
    rows=[]
    names=['V','Vx','Vy','Vz','Vxx','Vxy','Vyy','Vzx','Vzy','Vzz']
    new=np.array([-.1]+[100.]*9)
    old=np.array([.1]+[100.]*9)
    for k,name in enumerate(names):
        a=r[name]*old[k];b=r[name]*new[k]
        assert np.array_equal(b,-a) if k==0 else np.array_equal(b,a)
        rows.append(dict(component=name,old_factor=old[k],new_factor=new[k],
                         unit='mT m' if k==0 else ('nT' if k<4 else 'pT/m'),
                         raw_min=float(r[name].min()),raw_max=float(r[name].max()),
                         old_min=float(a.min()),old_max=float(a.max()),
                         corrected_min=float(b.min()),corrected_max=float(b.max()),
                         data_relation='exact negative of old scalar' if k==0 else 'unchanged'))
    with (RESULTS/'magnetic_conversion_audit.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    magnetization=np.loadtxt(ORIGINAL/'Applications/Magnetic/6-Magnetization.dat')
    assert magnetization.shape==(1036800,6)
    source_points_match=bool(np.max(np.abs((model[:,2]+model[:,3])/2-magnetization[:,0]))<1e-10 and np.max(np.abs((model[:,0]+model[:,1])/2-magnetization[:,1]))<1e-10)
    induced_y=model[:,7]-magnetization[:,4]
    induced_z=model[:,8]-magnetization[:,5]
    yz_difference=float(np.max(np.abs(induced_y-induced_z)))
    synthetic=point_dipole_test()
    stats,peaks=trace_tables(r,cases[0])
    source=[full,vector,PARAMETERS,modelpath,package,HERE/'RunTimeTest3.cpp',HERE/'run.pbs',
            RESULTS/'RunConfig.txt',RESULTS/'RuntimeSummary.csv',RESULTS/'RunTimeRecord.m',
            ORIGINAL/'Applications/Magnetic/6-Magnetization.dat',ORIGINAL/'Applications/Magnetic/Work3_MagnetizationModel.m',
            HERE/'PlotRunTimeTest3Magnetic.m',HERE/'AuditMagneticConventions.py',
            HERE/'README.md']
    figure=RESULTS/'fig9.png'
    with Image.open(figure) as image:
        image_geometry={figure.name:dict(width=image.width,height=image.height,
                                         format=image.format,dpi=image.info.get('dpi'))}
    manifest=dict(job_id=job,status='Standard RTT3 cluster run, conditional magnetic units.',
        generated_utc=datetime.now(timezone.utc).isoformat(),
        audit_runtime=dict(python=sys.version.split()[0],numpy=np.__version__,decimal_precision=60),
        source_files=[digest(p) for p in source],
        output_files=[digest(figure),digest(RESULTS/'magnetic_conversion_audit.csv'),digest(stats),digest(peaks)],
        image_geometry=image_geometry,
        data=dict(observations=n,observation_grid=[601,401],source_grid=[720,1440],
                  requested_tolerances=header[:2].tolist(),radius_km=6386.2,
                  input_to_model_max_abs_difference=delta.tolist(),coordinates_match_parameters=True,
                  original_2d_parameter_file_identical=digest(PARAMETERS)['sha256']==digest(ORIGINAL/'Works_Zhangetal2026/RunTimeTest3/MSIM.ForPar')['sha256'],
                  vector_max_abs_difference_nT=differences,
                  original_2d_result_file_identical=cases[0]['sha256']==digest(ORIGINAL/'Works_Zhangetal2026/RunTimeTest3/ResultM.dat')['sha256']),
        conversion=dict(raw_scalar='q=M_j I_j',raw_field='q_i=M_j I_ij',raw_gradient='q_ik=M_j I_ijk',
                        potential='U=-mu0/(4*pi)*q',field='B=-grad U',
                        conditional_input='M in A/m in a north/east/outward source basis; radii in km',
                        conditional_display_factors=[-.1]+[100]*9,
                        sign_check='Both sets of conversion factors use the same cluster output. Only the scalar changes sign.'),
        analytic_check=synthetic,
        limitations=[
            'Current parameter arrays reproduce the supplied 7-VIMModel.dat, but this does not establish the original remanence model unit or axis interpretation.',
            'Work3_MagnetizationModel.m divides KapaVIS by thickness for the induced term but directly adds RVIM components; the volumetric A/m interpretation of the latter is not established by available source.',
            'Work3_MagnetizationModel.m sets Mz=IVIMmyTesseroid+RVIMmz, not IVIMmzTesseroid+RVIMmz. The supplied data support equal induced y and z after remanent subtraction to recorded precision.',
            'Work3_MagnetizationModel.m forms B_core=[-Btheta,Bphi,-Br], conventionally north/east/down, while the current kernel expects source north/east/outward (identity rotation at coincident directions).',
            'The synthetic check tests the display factors. It cannot certify the field at the observation grid.'
        ],
        upstream_checks=dict(source_centres_match_magnetization_grid=source_points_match,
                             maximum_induced_y_minus_z_difference=yz_difference))
    (RESULTS/'magnetic_conversion_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps(dict(analytic_check=synthetic,data=manifest['data'],upstream_checks=manifest['upstream_checks'],scalar=rows[0]),ensure_ascii=False,indent=2))


if __name__=='__main__':main()
