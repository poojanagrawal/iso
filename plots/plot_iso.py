#!/usr/bin/env python

import numpy as np
import matplotlib.pyplot as plt
import glob
import matplotlib as mpl
import os
# import sys
# sys.path.append('/nas/longleaf/home/poojana/scripts/')

from model_classes import MESA,MIST,Star
    
    
def plot_hrd(files,
                    type = 'MIST',
                    Mmin = 0.0,
                    Mmax = 500.0,
                    phase_start = 0,
                    phase_lim = 15.0,
                    ls = None,
                    marker = None,
                    color = None,
                    label_name = None,
                    mass_as_text= False):
    
    for i, eachfile in enumerate(files):
        if type == 'MESA':
            t = MESA(eachfile,PreMS=True)
            if label_name == None:
                label = '{0:.2f}'.format(t.ini_mass)
            else:
                label = label_name
            if Mmin<=t.ini_mass<=Mmax:
                plt.plot(t.log_Teff,t.log_L,label = label, lw=0.7,ls= ls, marker = marker, color=color)
                plt.plot(t.log_Teff[0],t.log_L[0],'r.')


        elif type == 'MIST':
            t = MIST(eachfile,phase_start = phase_start,phase_lim=phase_lim)
#             label = '_nolegend_'
            if Mmin<=t.ini_mass<=Mmax:
                plt.plot(t.log_Teff,t.log_L, ls= ls, marker = marker, color=color)
        if mass_as_text:
            tx = t.log_Teff.iloc[0] + 0.1
            ty = t.log_L.iloc[0] -0.11
            plt.text(tx,ty,r"%.2f$\,{\rm M_\odot}$" %t.ini_mass,size = 6)
    
    if type == 'MESA':
        try:
            plt.legend(fontsize ='x-small', loc = 'lower left')
        except:
            pass
    
            
    plt.xlabel(r'log$_{10}$(T$_{\rm eff}$/K)')
    plt.ylabel('log$_{10}$(L/L$_\odot$)')
    return


if __name__ == "__main__":
    
    savefig = True
    
    tracks_path = '/proj/rodriguezlab/users/duncan_m/MESA_v11701/PISN_data/sample_tracks_060324'
    
    print('tracks path is', tracks_path)

    tracks = glob.glob(tracks_path+"/*.data")
    tracks.sort()

    print('total tracks', len(tracks))

    base_path = '/proj/rodriguezlab/users/poojan/stellar_tracks/PISN_test'
    
    eeps_path = os.path.join(base_path,'eeps')
    plot_path = base_path
                
    eeps = glob.glob(eeps_path+"/*.eep")
    eeps.sort()

    print('total eeps', len(eeps))
    Mmin = 0.1
    Mmax = 300
    phase_lim= 16.0
    phase_start = -1
    

    fig, ax = plt.subplots()
    plot_hrd(eeps,'MIST',Mmin,Mmax,marker = '.',color = 'k',phase_lim=phase_lim,phase_start=phase_start)
    plot_hrd(tracks,'MESA',Mmin,Mmax)
    ax.invert_xaxis()

    if savefig:
        filename = os.path.join(plot_path,'eep_test.png')
        print('saving file at',filename)
        plt.savefig(filename, dpi=200,bbox_inches='tight',pad_inches=0.2)
    plt.close()




