#!/usr/bin/env python

#   Copyright (C) 2027 Simon Crase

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
Plot path of particle skimming Jupiter and estimate deflection
'''

from argparse import ArgumentParser
from csv import reader
from logging import basicConfig,getLogger,INFO,FileHandler,StreamHandler,Formatter,DEBUG
from pathlib import Path
from time import strftime,time
from matplotlib.pyplot import figure, show
from matplotlib import rcParams
import numpy as np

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
    parser.add_argument('-m',default=2,type=int)
    parser.add_argument('-n',default=1000,type=int)
    parser.add_argument('--body',choices=['jupiter','titan'],default='jupiter')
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

def create_orbit(e=1.1,n=1000,a=1,MG=1):
    '''
    Used to plot orbit
    
    Parameters:
        e       Eccentricity
        n       Number of points
        a       Major axis
    '''    
    Z = np.zeros((n,2))
    v = np.zeros((n))
    r0 = np.inf
    B = np.pi/2
    p = a*(e**2 - 1)
    for i,f in enumerate(np.arange(-B,B,2*B/n)):
        cos_f = np.cos(f)
        r = p/(1 + e*cos_f)
        Z[i,0] = r*cos_f
        Z[i,1] = r*np.sin(f)
        r0  = min(r,r0)
        v[i] = np.sqrt(MG*(2/r + 1/a))
    return Z,r0,v
 
def create_surface(n=100,R=1):
    '''
    Used to plot surface of primary
    
    Parameters:
        n       Number of points
        R       Radius in km
    '''
    C = np.zeros((n,2))
    for i in range(n):
        theta = 2 * np.pi * i/n
        C[i,0] = R * np.cos(theta)
        C[i,1] = R * np.sin(theta)
    return C

def main():
    '''
    Plot path of particle skimming Jupiter and estimate deflection
    '''
    rcParams['text.usetex'] = True
    start  = time()
    args = parse_args()
    Logger.create(f'{Path(args.logs)/Path(__file__).stem}{strftime('%Y%m%d%H%M%S')}.log')              
    
    G = 6.672e-11            # Table A.1
    match args.body:
        case 'jupiter':
            M = 1898.6e24            # Table A.4
            R = 71398000             # Table A.4
            v_infty = 10000          # Exercise 2.3
        case 'titan':
            M = 1.345180354e23      # https://en.wikipedia.org/wiki/Titan_(moon)
            R = 2574765             # https://en.wikipedia.org/wiki/Titan_(moon)     
            v_infty = 5000          # Exercise 2.3
            
    a = G*M/v_infty**2
    C = create_surface(R=R)

    degree_symbol = r'$^\circ$'
    ee = r'$e^{\prime}=$'
    fig = figure(figsize=(12,12))
    fig.suptitle(Path(__file__).stem)
    ax1 = fig.add_subplot(1,2,1,adjustable='box',aspect=1.0)
    ax2 = fig.add_subplot(1,2,2)
    
    for e in [1.1,1.09,1.06,1.057]:
        Z,r0,v = create_orbit(e=e,n=args.n,a=a,MG=M*G)
        psi = np.rad2deg(2*np.asin(1/e))
        v0 = v.max()
        e_prime = 1 + 2*v_infty**2/v0**2
        ax1.scatter(Z[:,0],Z[:,1],s=1,label=rf'e={e},r0={r0:,.0f},$\psi=${psi:.2f}'+degree_symbol)
        ax2.plot(v,label=f'e={e},$v_0=${v0:,.0f},{ee}{e_prime:.4f}')
    ax1.scatter(C[:,0],C[:,1],s=1,label=rf'{args.body.title()} surface,R={R:,.0f}')    
    ax1.legend()
    ax2.legend()
    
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
