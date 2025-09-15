#!/usr/bin/env python

import numpy as np
import matplotlib.pyplot as plt
import glob
import matplotlib as mpl
import os
from itertools import product

import sys
sys.path.append('/nas/longleaf/home/poojana/scripts/')
from model_classes import MESA,MIST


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
    plt.ylabel(r'log$_{10}$(L/L$_\odot$)')
    return

def create_eep_input(zsun, vcrit, tracks_dir, eep_dir, nml_type, outfile):
    """
    creating input file for iso
    """
    with open(outfile, "w") as f:
        f.write("# zsun, v/vcrit (space separated)\n")
        f.write(f"{zsun} {vcrit}\n")
        f.write("# data directories: 1) history files, 2) eeps\n")
        f.write(f"{tracks_dir}\n")
        f.write(f"{eep_dir}\n")
        f.write("# control files\n")
        f.write(f"{nml_type}\n")

    return
# os.mkdir() is used to create a single directory, 
#and it raises an error if the parent directory doesn’t exist.

# os.makedirs() creates parent directories as needed, 
#allowing the creation of nested directories, 

if __name__ == "__main__":
    
    tracks_dir = '/proj/rodriguezlab/users/duncan_m/MESA_v11701/BH1_data'

    eeps_dir = '/proj/rodriguezlab/users/poojan/stellar_tracks/gaia/BH1'

    do_helium = False

    plot_iso = True
    
    rot_list = ['w_00']#,'w_40','w_80']

    rate_list = ['m15','p00','p15']

    ovs_list = ['115','335','555']

    zsun = 0.02

    vcrit_list = [0.0,0.4,0.8]

    kinds = ['hydrogen','helium']

for sub_folder,eachrot,eachrate,eachovs in product(
     kinds, rot_list, rate_list, ovs_list):
    
        # first get all the paths
        if sub_folder == 'helium':
            do_helium = True
        else:
            do_helium = False
            
        name = eachrate+'_'+eachovs

        tracks_path = os.path.join(tracks_dir,sub_folder,eachrot,name)
    
        print('tracks path is', tracks_path)
        
        base_path = os.path.join(eeps_dir,sub_folder,eachrot,name)
        
        eeps_path = os.path.join(base_path,'eeps')
        plot_path = os.path.join(base_path,'plots')
        
        input_file = os.path.join(plot_path,'iso_input.in')

        log_file = os.path.join(plot_path,'iso_log')
        
        # check if required eep dirs exist, if not create them
        if os.path.exists(eeps_path):
            print('eep path is', eeps_path)
        else:
            print('creating eep_folder: ',eeps_path)
            os.makedirs(eeps_path)
            os.makedirs(plot_path)
        
        # create the input file
        create_eep_input(zsun, eachrot, tracks_path, eeps_path, sub_folder, input_file)

        # run iso to make eep tracks
        run_cmd = "./make_eep %s > %s " %(input_file, log_file)

#                print(run_cmd)
        os.system(run_cmd)
        
        #analyze eeps and make plots
        if plot_iso:
            tracks = glob.glob(tracks_path+"/*.data")
            tracks.sort()
            
            print('total tracks', len(tracks))
            
            eeps = glob.glob(eeps_path+"/*.eep")
            eeps.sort()

            print('total eeps', len(eeps))
            Mmin = 0.1
            Mmax = 300
            phase_lim= 16.0
            phase_start = -1
            
            for i, eachfile in enumerate(eeps):
                t = MIST(eachfile,phase_lim=phase_lim,phase_start=-1)
                if do_helium:
                    if (len(t.log_Teff)<253):
                        print(os.path.basename(eachfile),t.ini_mass,len(t.log_Teff))
                else:
                    if (len(t.log_Teff)<808 and t.ini_mass>0.5):
                        print(os.path.basename(eachfile),t.ini_mass,len(t.log_Teff))
                if (i%10==0):
                    fig, ax = plt.subplots()
                    plot_hrd(eeps[i:i+10],'MIST',Mmin,Mmax,marker = '.',color = 'k',phase_start = phase_start,phase_lim=phase_lim)
                    plot_hrd(tracks[i:i+10],'MESA',Mmin,Mmax)
                    ax.invert_xaxis()
                    
                    filename = os.path.join(plot_path,'fig_'+str(i).zfill(2)+'.png')
                    print('saving file at',filename)
                    plt.savefig(filename, dpi=200,bbox_inches='tight',pad_inches=0.2)
                    plt.close()



            

                        




