import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from abc import ABCMeta
from matplotlib.collections import LineCollection
from collections import namedtuple


#Superclass
class Star(object):
    __metaclass__ = ABCMeta
    
    def __init__(self):
        self.path = ""
        self.header = 0
#         self.t = t
    #@abstractproperty #every subclass must define this method
    def _read_data(self):
        pass
    
    def _plot_HR(self):
        plt.plot(self.log_Teff,self.log_L)
        plt.xlabel('log[Teff/K]')
        plt.ylabel('log[L/L$_\odot$]')
        plt.gca().invert_xaxis()
        return
    def plot_HR_dydx(self,
                     dydx,
                     ax =None, 
                     cmap=None, 
                     cmap_label = None,
                     dydxmin=None,
                     dydxmax =None,
                     lim_dydx = False,
                     decorate_plot= True, 
                     mass_as_text = False,
                     
                     LogNorm = False):

#         dydx = self.dydx1
        if ax is None:
            fig = plt.figure()
        ax = ax or plt.gca()
    
        if cmap is None:
            cmap = 'plasma_r'
        else:
            cmap = plt.get_cmap(cmap)
            
        if dydxmin is None:
            if lim_dydx:
                dydxmin = 0.0
            else:
                dydxmin = dydx.min()
        if dydxmax is None:
            if lim_dydx:
                dydxmax = 1.0
            else:
                dydxmax = dydx.max()
                
        points = np.array([self.log_Teff,self.log_L]).T.reshape(-1,1, 2)
        segments = np.concatenate([points[:-1], points[1:]], axis=1)

        if LogNorm:
            norm = plt.LogNorm(dydxmin, dydxmax)
        else:
            norm = plt.Normalize(dydxmin, dydxmax)
        lc = LineCollection(segments, cmap=cmap, norm=norm)
        lc.set_array(dydx)
        line = ax.add_collection(lc)
        ax.autoscale()
        
        if mass_as_text:
            tx = self.log_Teff.iloc[0] + 0.1
            ty = self.log_L.iloc[0] -0.01
            ax.text(tx,ty,r"%.1f$\,{\rm M_\odot}$" %self.ini_mass,size = 8)
        if decorate_plot:    
            bar = plt.colorbar(line)
            bar.set_label(cmap_label)
            
            ax.set_xlabel('log[Teff/K]')
            ax.set_ylabel(r'log[L/L$_\odot$]')
            ax.invert_xaxis()
            
        HRD = namedtuple('HRD', 'line')

        return HRD(line)
    
    def get_phase_boundary(self):
        pbound = []
        phases = self.phase
        pold = phases.iloc[0]
        for i, p in enumerate(phases):
            if p!=pold:
                pbound.append(i)
                pold = p
        return pbound
            
    def plot_radius_lines(xmin,xmax,ypos):
        x = np.linspace(xmin,xmax,10)
        const = np.log10((4*3.14*5.67*1E-5*6.955*6.955*1E+20)/(3.839*1E+33))
        for R in (1,10,100,1000):
            y = const +2*np.log10(R)+4*x
            plt.plot(x,y,'--',color= 'grey',linewidth = 0.5)
            xpos = (ypos - const -2*np.log10(R))/4.0
            if xpos<xmax:
                plt.text(xpos,ypos,r"%g$\,{\rm R_\odot}$" % R, color="0.5",size=10)

        return

def get_MIST_start_from_phase(phase):
    if phase == -1 :
        start == 1
    elif (phase == 0) or (phase == 1):
        start = 202  
    elif phase == 2:
        start = 454   
    elif phase == 3: 
        start = 454   
    elif phase == 4: 
        start = 605
    elif phase == 5:
        start = 707

    return start

def get_MIST_lim_from_phase(phase):
    if phase == -1 :
        lim=202
    if (phase == 0) or (phase == 1):      
        lim = 454
    elif phase == 2:      
        lim = 605
    elif phase == 3:        
        lim = 605
    elif phase == 4:    
        lim = 707
    elif phase >= 5:
        lim = 808
          

    return lim
# class MIST/eep    
class MIST(Star):
    
    def __init__(self,
                 path,
                header = 11,
                phase_start = 0,
                phase_lim = 15,
                color = 'tab:pink',
                lim_cHeB = False,
                extra_columns=[]):
        super().__init__()
        self.path = path
        self.header = header
        self.color = color
        start = 1
        if phase_start>=0:
            start = get_MIST_start_from_phase(phase_start)
        start = start-1
        if phase_lim >=0:
            lim = get_MIST_lim_from_phase(phase_lim)

        self._read_data(path,start,lim,lim_cHeB,extra_columns)
        
    def _read_data(self,path,start,lim,lim_cHeB,extra_columns):
        with open(path) as f:
            content = [line.split() for line in f]
        hdr_list = content[self.header][1:]
        evolve_data = pd.read_table(path,names=hdr_list,\
                                    header=self.header,index_col=False, sep='\\s+')
#         if not PreMS:
#             evolve_data = evolve_data[202:]
#         evolve_data = evolve_data[(evolve_data.phase >=phase_start)&(evolve_data.phase <=phase_lim)]
        if lim_cHeB:
            evolve_data = evolve_data[(evolve_data["center_he4"]>0.01)]
            lim = -1
        self.log_Teff = evolve_data["log_Teff"][start:lim]
        self.log_L = evolve_data["log_L"][start:lim]
        self.log_R = evolve_data["log_R"][start:lim]
        if self.header==11:
            self.ini_mass = float(content[7][1])
        else:
            self.ini_mass = evolve_data["star_mass"].iloc[0]


        self.mass = evolve_data["star_mass"][start:lim]
        self.age = evolve_data["star_age"][start:lim]
        self.age = self.age*1E-6
        self.he_core_mass = evolve_data["he_core_mass"][start:lim]
        try:
            self.co_core_mass = evolve_data["c_core_mass"][start:lim]
        except:
            self.co_core_mass = evolve_data["co_core_mass"][start:lim]

        try:
            self.mdot = abs(evolve_data["star_mdot"])[start:lim]
            if any(self.mdot)>0:
                self.log_mdot = np.log10(abs(evolve_data["star_mdot"]))
            else:
                self.log_mdot = 0.0
        
            self.center_h1 = evolve_data["center_h1"][start:lim]
            self.center_he4 = evolve_data["center_he4"][start:lim]
            self.center_c12 = evolve_data["center_c12"][start:lim]
            self.surface_h1 = evolve_data["surface_h1"][start:lim]
            self.phase = evolve_data["phase"][start:lim]
            self.log_rhoc = evolve_data['log_center_T'][start:lim]
            self.log_Tc =  evolve_data['log_center_Rho'][start:lim]
            self.mass_conv_envelope = evolve_data["mass_conv_envelope"][start:lim]
        except:
            pass


        if extra_columns!=[]:
            self.data= {}
            for i, eachcolumn in enumerate(extra_columns):
                self.data[eachcolumn] = evolve_data[eachcolumn][start:lim]

class MESA(Star):
    def __init__(self,
                 path,
                header =5,
                PreMS=False):
        super().__init__()
        self.path = path
        self.header = header
        
        self._read_data(path,PreMS)
        
    def _read_data(self,path,PreMS):
        # with open(path) as f:
        #     content = [line.split() for line in f]
        # hdr_list = content[self.header][0:]
        evolve_data = pd.read_table(path,skiprows=self.header, sep='\\s+')

        if PreMS == False:
            ini_h1 = evolve_data.center_h1.iloc[0]-0.1
            evolve_data = evolve_data[(evolve_data.center_h1<ini_h1)]
            
        
        self.ini_mass = evolve_data["star_mass"].iloc[0]
            # self.ini_mass = float(content[2][5])
        self.log_Teff = evolve_data["log_Teff"]
        self.log_L = evolve_data["log_L"]
        self.log_R = evolve_data["log_R"]
        self.model_number = evolve_data["model_number"]

        self.mass = evolve_data["star_mass"]
        self.age = evolve_data["star_age"]*1E-6
        self.mdot = abs(evolve_data["star_mdot"])
        if any(self.mdot)>0:
            self.log_mdot = np.log10(abs(evolve_data["star_mdot"]))
        else:
            self.log_mdot = 0.0
        self.center_h1 = evolve_data["center_h1"]
        self.center_he4 = evolve_data["center_he4"]
        self.center_c12 = evolve_data["center_c12"]
        self.center_o16 = evolve_data["center_o16"]
        self.he_core_mass = evolve_data["he_core_mass"]
        try:
            self.co_core_mass = evolve_data["c_core_mass"]
        except:
            self.co_core_mass = evolve_data["co_core_mass"]
        try:
            self.mass_conv_envelope = evolve_data["mass_conv_envelope"]
            self.he_core_radius = evolve_data["he_core_radius"]
            self.center_gamma = evolve_data["center_gamma"]
        except:
            pass
        return
    
    
class METISSE(Star):
    def __init__(self,
                 path,
                header =0,
                phase_start=0,
                phase_lim=15,
                extra=2):
        super().__init__()
        self.path = path
        self.header = header
        self.read_data(path,phase_start,phase_lim,extra)
        
    def read_data(self,path,phase_start,phase_lim,extra):
        with open(path) as f:
            content = [line.split() for line in f]
        hdr_list = content[self.header][0:]
        evolve_data = pd.read_table(path,names=hdr_list,\
                                    header=self.header,index_col=False, sep='\\s+')
        evolve_data = evolve_data[(evolve_data.phase >=phase_start)&(evolve_data.phase <=phase_lim)&(evolve_data.e<=extra)]
        self.log_Teff = evolve_data["log_Teff"]
        self.log_L = evolve_data["log_L"]
        self.log_R = evolve_data["log_radius"]
        self.ini_mass = evolve_data["mass"].iloc[0]
        self.mass = evolve_data["mass"]
        self.age = evolve_data["time"]
        self.he_core_mass = evolve_data["He_core"]
        self.co_core_mass = evolve_data["CO_core"]
        self.phase = evolve_data["phase"]
        return self
    
class SSE(Star):
    def __init__(self,
                 path,
                header =0,
                phase_start=0,
                phase_lim=15,
                color = 'gold'):
        super().__init__()
        self.path = path
        self.header = header
        self._read_data(path,phase_start,phase_lim)
        self.color = color
        
    def _read_data(self,path,phase_start,phase_lim):
        with open(path) as f:
            content = [line.split() for line in f]
        hdr_list = content[self.header][0:]
        evolve_data = pd.read_table(path,names=hdr_list,\
                                    header=self.header,index_col=False, sep='\\s+')
        
        self.ini_mass = evolve_data["Mt"].iloc[0]
        evolve_data= evolve_data[(evolve_data.type <=phase_lim) & (evolve_data.type >=phase_start) \
                                 &(evolve_data['Tev(Myr)']>=0.0) ]
        self.log_Teff = evolve_data["log10(Teff)"]
        self.log_L = evolve_data["log10(L)"]
        self.log_R = evolve_data["log10(R)"]
        self.mass = evolve_data["Mt"]
        
        self.age = evolve_data["Tev(Myr)"]
        self.phase = evolve_data["type"]
        self.he_core_mass = evolve_data["Mc"] #depending on phase, it can also be co core mass
        self.epoch = evolve_data["epoch"]
        self.mcenv = evolve_data["Menv"]
        try:
            self.co_core_mass = evolve_data["Mcx"]
            self.mdot = evolve_data["wind"]
        except:
            pass

        return self
    

def get_start_from_phase(phase):
    if (phase == 0) or (phase == 1):
        start = 1  
    elif phase == 2:
        start = 253   
    elif phase == 3: 
        start = 404   
    elif phase == 4: 
        start = 430
    elif phase == 5:
        start = 607

    return start

def get_lim_from_phase(phase):
    if (phase == 0) or (phase == 1):      
        lim = 253
    elif phase == 2:      
        lim = 430
    elif phase == 3:        
        lim = 430
    elif phase == 4:    
        lim = 607
    elif phase >= 5:
        lim = 708

    return lim



class POLS(Star):
    
    
    def __init__(self,
                 path,
                header = 5,
                start = 0,
                lim = 1000,
                phase_start = -1,
                phase_lim = -1,
                extra_name = None,
                color = 'indigo'):
        super().__init__()
        self.path = path
        self.header = header
        self.color = color
        if phase_start>=0:
            start = get_start_from_phase(phase_start)-1
        
        if phase_lim >=0:
            lim = get_lim_from_phase(phase_lim)-1
        self.read_data(path,start,lim,extra_name)

    def read_data(self,path,start,lim,extra_name):
        with open(path) as f:
            content = [line.split() for line in f]
        mass = float(content[1][1])
        hdr_list = content[self.header][1:]
        evolve_data = pd.read_table(path,names=hdr_list,\
                                    header=self.header,index_col=False, sep='\\s+')
        
#         try:
# #             evolve_data= evolve_data[(evolve_data.phase <=phase_lim)]
#             self.phase = evolve_data["phase"]
#         except:
#             pass
        self.log_Teff = evolve_data["log_Te"][start:lim]
        self.log_L = evolve_data["log_L"][start:lim]
        self.log_R = evolve_data["log_R"][start:lim]
        
        self.mass = evolve_data["mass"][start:lim]
        self.ini_mass = evolve_data["mass"].iloc[0]
        self.age = evolve_data['age'][start:lim]*1E-6
        self.he_core_mass = evolve_data["Mc_He"][start:lim]
        self.co_core_mass = evolve_data["Mc_CO"][start:lim]
        
        try:
            self.log_rhoc = evolve_data["log_Dc"][start:lim]
            self.log_Tc = evolve_data["log_Tc"][start:lim]
            self.center_he4 = evolve_data["cHe4"][start:lim]
            self.center_c12 = evolve_data["cC12"][start:lim] 
            self.center_h1 = evolve_data["cH1"][start:lim]
            if extra_name is not None:
                self.extra = evolve_data[extra_name][start:lim]
        except:
            pass
        return self
       
    
    

class POLS_TRACK(Star):
    def __init__(self,
                 path,
                header = 2,
                start = 0,
                lim= 1000):
        super().__init__()
        self.path = path
        self.header = header
        self.read_data(path,start,lim)
        
    def read_data(self,path,start,lim):
        with open(path) as f:
            content = [line.split() for line in f]
        mass= float(content[0][1])
        hdr_list = content[self.header][0:]
        evolve_data = pd.read_table(path,names=hdr_list,\
                                    header=self.header,index_col=False, sep='\\s+')
        self.log_Teff = evolve_data["log_Te"][start:lim]
        self.log_L = evolve_data["log_L"][start:lim]
        self.log_R = evolve_data["log_R"][start:lim]
        self.ini_mass = mass
        self.mass = evolve_data["mass"][start:lim]
        self.age = evolve_data['age'][start:lim]*1E-6
        self.log_rhoc = evolve_data["log_Dc"][start:lim]
        self.log_Tc = evolve_data["log_Tc"][start:lim]
        self.he_core_mass = evolve_data["Mc_He"][start:lim]
        self.co_core_mass = evolve_data["Mc_CO"][start:lim]
        self.center_he4 = evolve_data["cHe4"][start:lim]
        self.center_c12 = evolve_data["cC12"][start:lim] 
        self.center_h1 = evolve_data["cH1"][start:lim]                            
        return self



class BOOST(Star):
    def __init__(self,
                 path,
                header =0,
                lim=1000,
                color = 'tab:olive'):
        super().__init__()
        self.path = path
        self.header = header
        self.color = color
        # with open(path) as f:
        #     content = [line.split() for line in f]
        evolve_data = pd.read_table(path,header=None,index_col=False, sep='\\s+')
        self.ini_mass = evolve_data.iloc[0,1] #change it to f 
        self.read_data(evolve_data,lim)
        
    def read_data(self,evolve_data,lim):

        self.log_L = evolve_data.iloc[:lim,3]
        self.log_Teff = np.log10(evolve_data.iloc[:lim,2])
        self.log_R = np.log10(evolve_data.iloc[:lim,4])
        self.mass = evolve_data.iloc[:lim,1]
        self.age = evolve_data.iloc[:lim,0]*1E-6
        self.log_mdot = evolve_data.iloc[:lim,5]
        
        self.flag = evolve_data.iloc[:lim,10]
        self.he_core_mass = evolve_data.iloc[:lim,24]
        self.co_core_mass = evolve_data.iloc[:lim,25]
        self.center_h1 = evolve_data.iloc[:lim,60]
        self.center_he4 = evolve_data.iloc[:lim,63]
        self.surface_h1 = evolve_data.iloc[:lim,26]
        return 

class BOOST_interp(Star):
    def __init__(self,
                 path,
                header =0,
                lim=1000,
                color = 'tab:olive'):
        super().__init__()
        self.path = path
        self.header = header
        self.color = color
        # with open(path) as f:
        #     content = [line.split() for line in f]
        evolve_data = pd.read_table(path,header=None,index_col=False, sep='\\s+')
        self.ini_mass = evolve_data.iloc[0,1] #change it to f 
        self.read_data(evolve_data,lim)
        
    def read_data(self,evolve_data,lim):

        self.log_L = evolve_data.iloc[:lim,3]
        self.log_Teff = np.log10(evolve_data.iloc[:lim,2])
        self.log_R = np.log10(evolve_data.iloc[:lim,4])
        self.mass = evolve_data.iloc[:lim,1]
        self.age = evolve_data.iloc[:lim,0]*1E-6
        self.log_mdot = evolve_data.iloc[:lim,5]
        
        self.flag = evolve_data.iloc[:lim,10]
        self.he_core_mass = evolve_data.iloc[:lim,24]
        self.co_core_mass = evolve_data.iloc[:lim,25]
        self.center_h1 = evolve_data.iloc[:lim,60]
        self.center_he4 = evolve_data.iloc[:lim,63]
        self.surface_h1 = evolve_data.iloc[:lim,26]
        return 
    
class BPASS(Star):
    def __init__(self,
                 path,
                header = 0,
                start = 0,
                lim = 10000,
                color = 'tab:purple',
                lim_cHeB = False):
        super().__init__()
        self.path = path
        self.header = header
        self.color = color
        #         with open(path) as f:
#             content = [line.split() for line in f]
        evolve_data = pd.read_table(path,header=None,index_col=False, sep='\\s+')
        self.read_data(evolve_data,lim,lim_cHeB)
        
    def read_data(self,evolve_data,lim,lim_cHeB):

        if lim_cHeB:
            evolve_data = evolve_data[(evolve_data.iloc[:lim,7]<0.1)]
        self.log_L = evolve_data.iloc[:lim,4]
        self.log_Teff = evolve_data.iloc[:lim,3]
        self.log_R = evolve_data.iloc[:lim,2]
        self.ini_mass = evolve_data.iloc[0,5] #change it to f 
        self.mass = evolve_data.iloc[:lim,5]
        self.age = evolve_data.iloc[:lim,1]*1E-6
        self.mdot = evolve_data.iloc[:lim,39] #(Msun/(1.989*s))
        self.mdot = self.mdot*(3.154e+7)
        if any(self.mdot)>0:
            self.log_mdot = np.log10(abs(self.mdot))
        else:
            self.log_mdot = 0.0
        self.he_core_mass = evolve_data.iloc[:lim,6]
        self.co_core_mass = evolve_data.iloc[:lim,7]
        self.ONe_core_mass = evolve_data.iloc[:lim,8]
        self.model_number = evolve_data.iloc[:lim,0]
        self.rem_mass = evolve_data.iloc[:lim,29]
    
        #center fractions aren't present
        self.total_h1 = evolve_data.iloc[:lim,16]
        self.total_he4 = evolve_data.iloc[:lim,17]
        self.total_c12 = evolve_data.iloc[:lim,18]
        self.surface_h1 = evolve_data.iloc[:lim,10]
        return     
    
    
class GENEVA(Star):
    def __init__(self,
                 path,
                header = 0,
                start = 0,
                lim = 1000,
                color = 'chocolate',
                lim_cHeB = False):
        super().__init__()
        self.path = path
        self.header = header
        self.color = color
        with open(path) as f:
            content = [line.split() for line in f]
        hdr_list = content[self.header][0:]
        hdr_list[17] = hdr_list[17]+'_1'
#         print(hdr_list[17])
        evolve_data = pd.read_table(path,names=hdr_list,skiprows=3,\
                                    header=self.header,index_col=False, sep='\\s+')
        evolve_data = evolve_data.loc[:,~evolve_data.T.duplicated(keep='last')]
        self.ini_mass = evolve_data["mass"].iloc[0]
        
        self.read_data(evolve_data,start,lim,lim_cHeB)
        
    def read_data(self,evolve_data,start,lim,lim_cHeB):
        
        if lim_cHeB:
            evolve_data = evolve_data[(evolve_data["4He_cen"]>0.1)] #4He_cen
#         self.log_Teff = evolve_data["lg(Teff)"][start:lim]
        #above picks thr first Teff, which is color corrected- 
        #we want not color corrected, need to define it separately
        self.log_Teff = evolve_data["lg(Teff)_1"][start:lim]
        self.log_L = evolve_data["lg(L)"][start:lim]
        const = np.log10((4*3.14*5.67*1E-5*6.955*6.955*1E+20)/(3.839*1E+33))
        self.log_R = (self.log_L-4*self.log_Teff -const)/2
        self.mass = evolve_data["mass"][start:lim]
        self.age = evolve_data["time"][start:lim]*1E-6
        self.log_rhoc = evolve_data["lg(rhoc)"][start:lim]
        self.log_Tc = evolve_data["lg(Tc)"][start:lim]
        self.log_mdot = evolve_data["lg(Md)"][start:lim]
#         self.he_core_mass = evolve_data["Mc_He"][start:lim]
        self.he_core_mass = evolve_data["Mcc/Mt"][start:lim]
        self.he_core_mass = self.he_core_mass*self.mass
#           tracks don't give core masses
#         self.he_core_mass = -1.0
#         self.co_core_mass = -1.0
        self.center_h1 = evolve_data["1H_cen"][start:lim]                            
        self.center_he4 = evolve_data["4He_cen"][start:lim]
        self.center_c12 = evolve_data["12C_cen"][start:lim] 
        self.surface_h1 = evolve_data["1H_surf"][start:lim] 
        return self

class PARSEC(Star):
    def __init__(self,
                 path,
                header =0,
                phase_start=0,
                phase_lim=15,
                start = 0,
                lim = 10000,
                color = 'tab:cyan',
                lim_cHeB = False):
        super().__init__()
        self.path = path
        self.header = header
        self.color = color
        self.read_data(path,start,lim,lim_cHeB)
        
    def read_data(self,path,start,lim,lim_cHeB):
        with open(path) as f:
            content = [line.split() for line in f]
        hdr_list = content[self.header][0:]
#         print (hdr_list[10])


        evolve_data = pd.read_table(path,names=hdr_list,\
                                    header=self.header,index_col=False, sep='\\s+') 
        
        self.ini_mass = evolve_data["MASS"].iloc[0]
        evolve_data= evolve_data[(evolve_data.PHASE >=4)]
        if lim_cHeB:
            evolve_data = evolve_data[(evolve_data["HE_CEN"]>0.01)]
        
        self.log_Teff = evolve_data["LOG_TE"][start:lim]
        self.log_L = evolve_data["LOG_L"][start:lim]
        const = np.log10((4*3.14*5.67*1E-5*6.955*6.955*1E+20)/(3.839*1E+33))
        self.log_R = (self.log_L-4*self.log_Teff -const)/2
#         self.log_R = evolve_data["LOG_R"][start:lim]
        self.mdot = evolve_data["LOG_RAT"][start:lim]
        self.mdot = (10** self.mdot)*(3.154e+7)
        if any(self.mdot)>0:
            self.log_mdot = np.log10(abs(self.mdot))
        else:
            self.log_mdot = 0.0
    
        self.mass = evolve_data["MASS"][start:lim]
        self.age = evolve_data["AGE"][start:lim]*1E-6
        self.he_core_mass = evolve_data["M_CORE_HE"][start:lim]
        self.co_core_mass = evolve_data["M_CORE_C"][start:lim]
        self.center_he4 = evolve_data["HE_CEN"][start:lim]
        self.center_c12 = evolve_data["C_cen"][start:lim] 
        self.center_h1 = evolve_data["H_CEN"][start:lim]  
        self.surface_h1 = evolve_data["H_SUP"][start:lim] 
        self.phase = evolve_data["PHASE"]    
        return self
    
class BSE_primary(Star):
    def __init__(self,
                 path,
                header = 0,
                phase_lim=15,
                lim_disrupt=False):
        super().__init__()
        self.path = path
        self.header = header
        self._read_data(path,phase_lim,lim_disrupt)
        
    def _read_data(self,path,phase_lim,lim_disrupt):
#         with open(path) as f:
#             content = [line.split() for line in f]
        evolve_data = pd.read_table(path,header=self.header,index_col=False, sep='\\s+')
        age = evolve_data.iloc[:,0]
        phase = evolve_data.iloc[:,1]
        evolve_data= evolve_data[(phase<=phase_lim) & (age>=0.0)]
        if lim_disrupt:
            try:
                evolve_data= evolve_data[evolve_data.iloc[:,21]>0.0]
            except:
                evolve_data= evolve_data[evolve_data.iloc[:,17]>0.0]
        self.age = evolve_data.iloc[:,0]
        self.phase = evolve_data.iloc[:,1]
        self.ini_mass = evolve_data.iloc[0,3] #change it to f 
        self.mass = evolve_data.iloc[:,3]
        self.he_core_mass = evolve_data.iloc[:,5]
        self.log_R = evolve_data.iloc[:,7]
        self.roche_radius = evolve_data.iloc[:,9]
        self.log_L = evolve_data.iloc[:,11]
        self.log_Teff = 3.762 + 0.25*(self.log_L - 2.0*self.log_R)
        self.spin = evolve_data.iloc[:,13]        
        self.mdot = evolve_data.iloc[:,15] 

        try:
            self.mcenv = evolve_data.iloc[:,17]
            self.rcenv = evolve_data.iloc[:,19]
            self.separation = evolve_data.iloc[:,21] 
            self.ecc = evolve_data.iloc[:,22] 
        except:
            self.separation = evolve_data.iloc[:,17] 
            self.ecc = evolve_data.iloc[:,18] 
        return     
    
class BSE_secondary(Star):
    def __init__(self,
                 path,
                header = 0,
                phase_lim=15,
                lim_disrupt = False):
        super().__init__()
        self.path = path
        self.header = header
        self._read_data(path,phase_lim,lim_disrupt)
        
    def _read_data(self,path,phase_lim,lim_disrupt):
        with open(path) as f:
            content = [line.split() for line in f]
        evolve_data = pd.read_table(path,header=self.header,index_col=False, sep='\\s+')
        age = evolve_data.iloc[:,0]
        phase = evolve_data.iloc[:,2]
        evolve_data= evolve_data[(phase<=phase_lim) & (age>=0.0)]
        if lim_disrupt:
            try:
                evolve_data= evolve_data[evolve_data.iloc[:,21]>0.0]
            except:
                evolve_data= evolve_data[evolve_data.iloc[:,17]>0.0]
            
        self.age = evolve_data.iloc[:,0]
        self.phase = evolve_data.iloc[:,2]
        self.ini_mass = evolve_data.iloc[0,4] #change it to f 
        self.mass = evolve_data.iloc[:,4]
        self.he_core_mass = evolve_data.iloc[:,6]
        self.log_R = evolve_data.iloc[:,8]
        self.roche_radius = evolve_data.iloc[:,10]
        self.log_L = evolve_data.iloc[:,12]
        self.log_Teff = 3.762 + 0.25*(self.log_L - 2.0*self.log_R)
        self.spin = evolve_data.iloc[:,14]        
        self.mdot = evolve_data.iloc[:,16] 
        try:
            self.mcenv = evolve_data.iloc[:,18]
            self.rcenv = evolve_data.iloc[:,20]
            self.separation = evolve_data.iloc[:,21] 
            self.ecc = evolve_data.iloc[:,22] 
        except:
            self.separation = evolve_data.iloc[:,17] 
            self.ecc = evolve_data.iloc[:,18] 
        return     
        return 

    