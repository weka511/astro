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
from orbital import get_eccentric_anomaly, get_true_anomaly

__version__ = '1.0'
__author__ = 'Simon Crase'

def parse_args():
    '''
    Parse command line arguments
    '''
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--logs',default='./logs', help=f'Path to log files')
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

def main():
    '''
    Show how much of unilluminated side of Jupiter was observable
    '''

    start  = time()
    args = parse_args()
    Logger.create(f'{Path(args.logs)/Path(__file__).stem}{strftime('%Y%m%d%H%M%S')}.log')
    # Orbit of spacecraft
    a = 3.137
    e = 0.690
    varpi = np.radians(82.2)
    M_322_prior = np.radians(45.7)   # mean anomaly 322 days prior to impact
    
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
    elapsed = time() - start
    minutes = int(elapsed/60)
    seconds = elapsed - 60*minutes
    print (f'Elapsed Time {minutes} m {seconds:.2f} s')

    
if __name__ == '__main__':
    try:
        main()
    except Exception as e:
        Logger.instance.exception(e,stack_info=True)
