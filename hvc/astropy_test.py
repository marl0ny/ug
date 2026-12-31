from astropy.io import fits
with fits.open('./fits/CAR_G07.fits') as hdul:
    # hdul.info()
    header = hdul[0].header
    for k in header:
        if k[0] == 'C':
            print(k, header[k])
    stuff = hdul[0]