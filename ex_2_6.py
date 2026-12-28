#!/usr/bin/env python

#   Copyright (C) 2026 Simon Crase

#   This program is free software: you can redistribute it and/or modify
#   it under the terms of the GNU General Public License as published by
#   the Free Software Foundation, either version 3 of the License, or
#   (at your option) any later version.

#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.

#  You should have received a copy of the GNU General Public License
#  along with this program.  If not, see <https://www.gnu.org/licenses/>.

'''
Exercise 2.6. Calculate separation between Comet P/Swift-Tuttle and Earth on 14 August 2126.
'''

from argparse import ArgumentParser
from csv import reader
from logging import basicConfig,getLogger,INFO,FileHandler,StreamHandler,Formatter,DEBUG
from pathlib import Path
from time import strftime,time
from matplotlib.pyplot import figure, show
from matplotlib import rcParams
import numpy as np
from orbital import get_eccentric_anomaly, get_true_anomaly, get_XYZ, get_mean_anomaly
from julian import Calendar

__version__ = '1.0'
__author__ = 'Simon Crase'

def parse_args():
    '''
    Parse command line arguments
    '''
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--figs', default='./figs', help=f'Path to plots')
    parser.add_argument('--logs',default='./logs', help=f'Path to log files')
    parser.add_argument('--show',default=False,action='store_true',help='Used to display figure')
    return parser.parse_args()


class Logger: 
    '''
    Singleton Logger
    '''
    instance = None
    
    @staticmethod
    def create(path_name:str):
        '''
        Set up console logger and file logger
        
        Parameters:
            path_name    Path name for log file
        '''
        def add_handler(handler,logger,formatter=Formatter('%(message)s'),level:int=INFO):
            handler.setLevel(level)
            handler.setFormatter(formatter)
            logger.addHandler(handler)    
        Logger.instance = getLogger(__name__)
        Logger.instance.setLevel(DEBUG)
        add_handler(FileHandler(path_name),Logger.instance,level=DEBUG)
        add_handler(StreamHandler(),Logger.instance)   
        np.set_printoptions(linewidth=np.nan) # Prevent lines being split when we log numpy arrays


    
def get_position_earth(deltaT,a=1,e=0.0167,varpi=np.radians(102.996)):
    T = np.sqrt(a**3)       # Period in years
    n = 2*np.pi/T           # Mean motion (2.25)    
    f = get_true_anomaly(e=e,
                         E=get_eccentric_anomaly(e=e,
                                                 M=get_mean_anomaly(deltaT,n)))
    r = a*(1 - e**2)/(1 + e*np.cos(f))
    return r*np.array([np.cos(f+varpi),np.sin(f+varpi),0])

def get_position_comet(deltaT,a=26.35441,e=0.96362,I=np.radians(113.408),
                       omega=np.radians(152.979),Omega=np.radians(139.430)):
    deltaT = 48821.609      # FIXME
    T = np.sqrt(a**3)       # Period in years
    n = 2*np.pi/T           # Mean motion (2.25)     

    E = get_eccentric_anomaly(e=e,
                              M=get_mean_anomaly(deltaT,n))
    x = a*(np.cos(E)-e)
    y = a*np.sqrt(1-e**2)*np.sin(E)
    r = a*(1-e*np.cos(E))
    f = 2 * np.atan(np.sqrt((1+e)/(1-e))*np.tan(E/2))
    #r = a*(1 - e**2)/(1 + e*np.cos(f))  # min = 0.9588
    return get_XYZ(omega=omega,I=I,Omega=Omega,f=f,r=r)

#Earth: [ 0.77376232 -0.65422745  0.        ]
#Comet: [-3.46069655 -0.30495279 -5.73429515]
#Separation: 7.136860346527017
#Elapsed Time 0 m 3.80 s

def main():
    '''
    Calculate position of Earth and Comet P/Swift-Tuttle on 14 August 2126,
    and, henece, calculate their separation.
    '''
    rcParams['text.usetex'] = True
    start  = time()
    args = parse_args()
    Logger.create(f'{Path(args.logs)/Path(__file__).stem}{strftime('%Y%m%d%H%M%S')}.log')
    T0 = Calendar.get_julian_date(1993,1,4,3)   # Time Earth is at perihelion
    T1 = Calendar.get_julian_date(2126,8,14,12) # Time of interest for exercise
    DT_earth = T1 - T0
    assert DT_earth == 48799.375
    T2 = Calendar.get_julian_date(1992,12,12,21+23/60)  # Time Comet is at perihelion
    DT_comet = T1 - T2
    np.testing.assert_allclose(DT_comet,48821.609)
    xyz0 = get_position_earth(DT_earth)
    print (f'Earth: {xyz0}')
    xyz1 = get_position_comet(DT_comet)
    print (f'Comet: {xyz1}')
    separation = np.linalg.norm(xyz0-xyz1)
    print(f'Separation: {separation}')
    fig = figure(figsize=(12,12))
    fig.suptitle(Path(__file__).stem)
    ax1 = fig.add_subplot(1,1,1)
    ...
    fig.tight_layout(h_pad=2)
    fig.savefig(Path(args.figs)/Path(__file__).stem)    
    elapsed = time() - start
    minutes = int(elapsed/60)
    seconds = elapsed - 60*minutes
    print (f'Elapsed Time {minutes} m {seconds:.2f} s')
    if args.show:
        show()
    
if __name__ == '__main__':
    try:
        main()
    except Exception as e:
        Logger.instance.exception(e,stack_info=True)
