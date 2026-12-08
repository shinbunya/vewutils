def searchNearestFeatureIDAtLonLat(hydrofabricfile,lon,lat):
    pass

def getDischarge(repository_version, init_date, end_date, dt, dest_feature_ids):
    import os
    import sys
    from pathlib import Path
    import numpy as np
    from datetime import datetime
    if repository_version == 1.2:
        import boto3
        from botocore import UNSIGNED
        from botocore.config import Config

    # init_date = datetime.strptime(init, '%Y%m%d %H:%M:%S')
    # end_date = datetime.strptime(end, '%Y%m%d %H:%M:%S')
    df = (end_date-init_date).total_seconds()
    ndt = int(np.round(df/dt) + 1)

    import datetime
    import netCDF4 as nc

    Q = np.zeros(shape=(len(dest_feature_ids),len(range(ndt))))
    t_name = [init_date + datetime.timedelta(seconds=i*dt) for i in range(ndt)]

    if repository_version == 1.2:
        # url='https://nwm-archive.s3.amazonaws.com/'   #NWM v1.2 retrospective
        # for i in range(ndt):
        #     #t_name[i] = init_date + datetime.timedelta(seconds=i*dt)
        #     yy = t_name[i].strftime('%Y')
        #     filename =  t_name[i].strftime('%Y%m%d%H%M')+'.CHRTOUT_DOMAIN1.comp'
        #     path = url + yy + '/' + filename 
        #     try:
        #         aux = wget.download(path)
        #     except:
        #         aux = wget.download(path)
        #         pass  
        #     ds = nc.Dataset(aux)
        #     feature_id = ds['feature_id'][:]
        #     lut = {v:i for i, v in enumerate(feature_id.data)}
        #     Q[:,i] = ds['streamflow'][ids]
        #     os.remove(aux)
        url='nwm-archive'   #NWM v1.2 retrospective
        print('Retrieving data from {:s}'.format(url))
        s3 = boto3.client('s3', config=Config(signature_version=UNSIGNED))
        for i in range(ndt):
            #t_name[i] = init_date + datetime.timedelta(seconds=i*dt)
            yy = t_name[i].strftime('%Y')
            filename =  t_name[i].strftime('%Y%m%d%H%M')+'.CHRTOUT_DOMAIN1.comp'
            path = yy + '/' + filename
            cachedir = os.environ["NWM12_RES_CACHE_DIR"] 
            cache_filename = cachedir + '/' + path
            
            if Path(cache_filename).is_file():
                print('Found in local cache: {:s} ({:d}/{:d})'.format(path,(i+1),ndt))
            else:
                print('Downloading {:s} ({:d}/{:d})'.format(path,(i+1),ndt))
                Path(cachedir + '/' + yy).mkdir(parents=True, exist_ok=True)
                try:
                    s3.download_file(url,path,cache_filename)
                except:
                    s3.download_file(url,path,cache_filename)
                    pass
            ds = nc.Dataset(cache_filename)
            if i == 0:
                feature_id = ds['feature_id'][:]
                lut = {v:i for i, v in enumerate(feature_id.data)}
                ids = [lut[f] for f in dest_feature_ids]
            Q[:,i] = [ds['streamflow'][id] for id in ids]
            ds.close()
    elif repository_version in (2.1, 3.0):
        # NWM retrospective Zarr stores on AWS: only the requested reaches and times are read
        import fsspec
        import xarray as xr
        url = {2.1: 'https://noaa-nwm-retrospective-2-1-zarr-pds.s3.amazonaws.com/chrtout.zarr',  # NWM v2.1 retrospective, 1979-2020
               3.0: 'https://noaa-nwm-retrospective-3-0-pds.s3.amazonaws.com/CONUS/zarr/chrtout.zarr'}[repository_version]  # NWM v3.0 retrospective, 1979-2023-01
        print('Retrieving data from {:s}'.format(url))
        ds = xr.open_zarr(fsspec.get_mapper(url), consolidated=True)
        times = np.array([t.replace(tzinfo=None) for t in t_name], dtype='datetime64[ns]')
        q = ds['streamflow'].sel(feature_id=list(dest_feature_ids), time=times).transpose('feature_id', 'time')
        Q[:,:] = q.values
        print('Retrieved {:d} reaches x {:d} times'.format(*Q.shape))
    elif repository_version == 'operational':
        # NWM operational analysis (analysis_assim, tm00) archived on Google Cloud since 2018-09-17.
        # Files are read into memory; a local copy is used instead if NWMOP_RES_CACHE_DIR holds one.
        import urllib.request
        url='https://storage.googleapis.com/national-water-model'
        print('Retrieving data from {:s}'.format(url))
        cachedir = os.environ.get("NWMOP_RES_CACHE_DIR", "")
        for i in range(ndt):
            path = t_name[i].strftime('nwm.%Y%m%d') + '/analysis_assim/' + \
                   t_name[i].strftime('nwm.t%Hz') + '.analysis_assim.channel_rt.tm00.conus.nc'
            cache_filename = cachedir + '/' + path

            if cachedir and Path(cache_filename).is_file():
                print('Found in local cache: {:s} ({:d}/{:d})'.format(path,(i+1),ndt))
                ds = nc.Dataset(cache_filename)
            else:
                print('Streaming {:s} ({:d}/{:d})'.format(path,(i+1),ndt))
                try:
                    buf = urllib.request.urlopen(url + '/' + path).read()
                except:
                    buf = urllib.request.urlopen(url + '/' + path).read()
                    pass
                ds = nc.Dataset('inmemory.nc', memory=buf)
            if i == 0:
                feature_id = ds['feature_id'][:]
                lut = {v:i for i, v in enumerate(feature_id.data)}
                ids = [lut[f] for f in dest_feature_ids]
            Q[:,i] = [ds['streamflow'][id] for id in ids]
            ds.close()
    else:
        sys.exit('Unrecognized repository option')

    return t_name, Q
            
