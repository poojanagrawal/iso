#!/usr/bin/env python

import numpy as np
import os
from itertools import product

import matplotlib.pyplot as plt
import glob
import sys
sys.path.append('plots')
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

def make_plot(tracks_path,eeps_path):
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
    return


def create_eep_input(Zini,zsun, vcrit, tracks_path, eep_dir, nml_type, outfile):
    """
    creating input file for iso
    """

    Yini = 0.244 + 1.226 * Zini

    with open(outfile, "w") as f:
        f.write("# initial_Z, initial_Y , zsun, v/vcrit (space separated)\n")
        f.write(f"{Zini} {Yini} {zsun} {vcrit}\n")
        f.write("# data directories: 1) history files, 2) eeps\n")
        f.write(f"{tracks_path}\n")
        f.write(f"{eep_dir}\n")
        f.write("# control files\n")
        f.write(f"{nml_type}\n")

    return

BASE_DIR = '/home/poojan/softwares/MESA/' #for biham

# BASE_DIR = '/STER/poojan/MESAgrid' # for pleiad

run_folder = ''

# run_folder = 'rmmlt_ovs'

plot_iso = False
    
zsun = 0.014

Zlist = [0.014,0.008,0.045]

Mlist = [1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 3.0, 4.0, 5.0, 7.0, 9.0, 11.0, 15.0, 20.0, 25.0]

Rot_list = [6e-1,4e-1,2e-1,1e-1,1e-2,1e-3,1e-4]

Xctrl_list = ['','rotation','magnetorotational']

Ovsf_list = [0.014, 0.016, 0.018, 0.02]


# kinds = ['hydrogen']#,'helium']

# for sub_folder,eachrot,eachrate,eachovs in product(
#      kinds, rot_list, rate_list, ovs_list):
    

sub_folder = 'hydrogen'   

for Zini,mass,rot,ovsf,xctrl in product(
     Zlist, Mlist,Rot_list, Ovsf_list, Xctrl_list):

    if (xctrl!='') & ((rot==0.0) or (ovsf!=0.02)):
        continue

    # first get all the paths

    if run_folder == '':
        input_dir = os.path.join(BASE_DIR,f"Z{Zini:.3f}")
    else:
        input_dir = os.path.join(BASE_DIR,run_folder)

    name = f"M{mass:06.2f}_w{rot:.4f}_f{ovsf:.4f}"
    if xctrl!='':
        name = name + f"_{xctrl}"
    print(name)

    if sub_folder == 'helium':
        do_helium = True
    else:
        do_helium = False

    tracks_path = os.path.join(input_dir,'history',name)

    print('tracks path is', tracks_path)
    
    # base_dir_eeps = '/home/poojan/softwares/MESA/rmmlt_ovs/eeps/'
    # output_dir = os.path.join(base_dir_eeps,sub_folder,rot,name)
    
    output_dir = input_dir

    eeps_path = os.path.join(output_dir,'eeps')
    plot_path = os.path.join(output_dir,'plots')
    
    input_file = os.path.join(plot_path,'iso_input.in')

    log_file = os.path.join(plot_path,'iso_log')
    
    # check if required eep dirs exist, if not create them
    if os.path.exists(eeps_path):
        print('eep path is', eeps_path,plot_path)
    else:
        print('creating eep path: ',eeps_path,plot_path)
        os.makedirs(eeps_path)

    if os.path.exists(plot_path) is False:
        os.makedirs(plot_path)
    
    # os.mkdir() is used to create a single directory, 
    #and it raises an error if the parent directory doesn’t exist.

    # os.makedirs() creates parent directories as needed, 
    #allowing the creation of nested directories, 


    # create the input file
    create_eep_input(zsun, Zini,rot, tracks_path, eeps_path, sub_folder, input_file)

    # run iso to make eep tracks
    # run_cmd = "./make_eep %s > %s " %(input_file, log_file)
    run_cmd = f"./make_eep %s " %input_file

#   print(run_cmd)
    os.system(run_cmd)
    # rename eep file
    src_name =  os.path.join(eeps_path,"history_MS.data.eep")
    dest_name = os.path.join(eeps_path,name+".eep")
    # print(dest_name)
    copy_cmd = f'mv {src_name} {dest_name}'
    # print(copy_cmd)
    os.system(copy_cmd)
    
    #analyze eeps and make plots
    if plot_iso:
        make_plot(tracks_path,eeps_path)
        


        

                    




