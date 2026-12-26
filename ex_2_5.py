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
   Exercise 2.5 
   In July 1994 the Galileo spacecraft, on its way to Jupiter, observed the 
   fragments of Comet Shoemaker-Levy 9 impacting the planet
'''

from argparse import ArgumentParser
from csv import reader
from logging import basicConfig,getLogger,INFO,FileHandler,StreamHandler,Formatter,DEBUG
from pathlib import Path
from time import strftime,time
import numpy as np
from matplotlib.pyplot import figure, show
from orbital import get_eccentric_anomaly, get_true_anomaly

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

def get_position_craft(a=3.137,e=0.690,varpi=np.radians(82.2),M_322_prior=np.radians(45.7)):
    '''
     Orbit of spacecraft
         a
         e
         varpi
         M_322_prior mean anomaly 322 days prior to impact
    '''        
    T = np.sqrt(a**3)       # Period in years
    n = 2*np.pi/T           # Mean motion (2.25)
    M = M_322_prior + n * 322/365 #Mean anomaly at time of impact
    E = get_eccentric_anomaly(e=e,M=M)
    f = get_true_anomaly(e=e,E=E)
    r = a*(1-e**2)/(1 + e*np.cos(f))
    theta = f + varpi
    Logger.instance.info('At time of impact')
    Logger.instance.info(f' Mean anomaly = {M:4f} radians, {np.rad2deg(M):2f} degrees')
    Logger.instance.info(f' Eccentric anomaly = {E:4f} radians, {np.rad2deg(E):2f} degrees')
    Logger.instance.info(f' true anomaly= {f:4f} radians, {np.rad2deg(f):2f} degrees')
    Logger.instance.info(f' radial distance from sun = {r:4f} au.')
    Logger.instance.info(f' true longitude = {theta:4f} radians, {np.rad2deg(theta):2f} degrees')
    return r, theta
        
def get_position_jupiter(r0 = 5.417,theta0 = np.deg2rad(225.4)):
    '''
    Used to locate Jupiter
    '''
    return r0,theta0

def get_cartesian(r,theta):
    '''
    Determine x and y coordinates for display
    '''
    return r*np.cos(theta),r*np.sin(theta)

def get_angle(x1,y1,x0,y0,text='Jupiter to Galileo'):
    '''
    Determine angle of line joining 2 points
    
    Parameters:
        x1
        y1
        x0
        y0
        text
        
    Returns:
       Angle between line (from x0,y0) to (x1,y1) and x-axis, in radians
    '''
    theta = np.atan2(y1-y0,x1-x0)
    Logger.instance.info(f' {text} = {theta} radians')
    return theta
    
def main():
    '''
    Calculate eccentric anomaly, true anomaly, radial distance from sun, and true longitude 
    at the time of impact.
    Establish how much of unilluminated side of Jupiter was observable
    '''
    start  = time()
    args = parse_args()
    Logger.create(f'{Path(args.logs)/Path(__file__).stem}{strftime('%Y%m%d%H%M%S')}.log')
    
    delta = 0.5    # Used to set end of terminator
    r, theta = get_position_craft()
    x1,y1 = get_cartesian(r,theta)
    
    r0, theta0 = get_position_jupiter()
    x0,y0 = get_cartesian(r0,theta0)
    
    theta_galileo = get_angle(x1,y1,x0,y0)
    theta_jupiter = get_angle(x0,y0,0,0,text='Sun Jupiter')
    # The area of the illuminated portion is the angle between normal (Sun/Jupiter)
    # and Jupiter Galileo
    galileo_unilluminated = np.pi - abs(theta_galileo -theta_jupiter)
    Logger.instance.info(f'Fraction of unilluminated side that is visible from Galileo {galileo_unilluminated/np.pi}')
    
    fig = figure(figsize=(8,8))
    fig.suptitle(Path(__file__).stem)
    ax1 = fig.add_subplot(1,1,1,adjustable='box',aspect=1.0)
    ax1.scatter(0,0,marker=r'$\odot$',label='Sol')
    ax1.scatter(x1,y1,label='Galileo',marker='D')
    ax1.scatter(x0,y0,label=r'Jupiter',s=100,marker='*')
    ax1.plot([0,x0],[0,y0],
             label='Jupiter relative to Sol',
             linestyle=':',
             c='xkcd:gray')
    ax1.plot([x0,x1],[y0,y1],
             label='Galileo relative to Jupiter',
             linestyle='-.',
             c='xkcd:gray')
    terminator = lambda x: y0 - (x0/y0)*(x-x0)
    ax1.plot([x0-delta,x0+delta],[terminator(x0-delta),terminator(x0+delta)],
             label='Terminator',
             linestyle='--',
             c='xkcd:gray')
    ax1.legend()
    _,xmax = ax1.get_xlim()
    _,ymax = ax1.get_ylim()
    ax1.set_xlim(x0-delta,xmax)
    ax1.set_ylim(terminator(x0+delta),ymax)
    ax1.set_title(f'Fraction of unilluminated side that is visible from Galileo {galileo_unilluminated/np.pi:.0%}')
    
    fig.tight_layout(h_pad=2,pad=5)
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
