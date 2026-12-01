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

'''Explore vertices of icosahedron (used for proof of therem R/r)'''

from argparse import ArgumentParser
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
 
def create_vertices():
    '''
    Populate an array with the vertices for the Icosahedron
    '''
    phi = (1 + np.sqrt(5))/2
    product = np.zeros((12,3))
    product[0,:] = np.array([0,1,phi])
    product[1,:] = np.array([0,1,-phi])
    product[2,:] = np.array([0,-1,phi]) 
    product[3,:] = np.array([0,-1,-phi])  
    
    product[4,:] = np.array([1,phi,0])
    product[5,:] = np.array([1,-phi,0])
    product[6,:] = np.array([-1,phi,0])
    product[7,:] = np.array([-1,-phi,0])
    
    product[8,:] = np.array([phi,0,1])
    product[9,:] = np.array([phi,0,-1])
    product[10,:] = np.array([-phi,0,1])
    product[11,:] = np.array([-phi,0,-1])
    return product

def create_distances(vertices):
    '''
    Populate an array with the distances between each pair of vertices,
    setting the dtsnance bweeen each vertex and itself to infinity instead
    of zero. This facuilitates computation of nearest distinct vertices
    '''
    product = np.full((12,12),np.inf)
    for i in range(12):
        for j in range(12):
            if i != j:
                product[i,j] = np.linalg.norm(vertices[i]-vertices[j])
    return product    

def create_ordered_triple(a,c,e):
    '''
    Convert a traingle to a canonical form
    '''
    triple = [int(a),int(c),int(e)]
    m0 = min(triple)
    triple.remove(m0)
    m1 = min(triple)
    triple.remove(m1)
    return [m0,m1,triple[0]]

def create_triangles(args_minima):
    '''
    Create a collection of unique triangles
    '''
    def generate_successors(a,b):
        for c,d in args_minima:
            if b == c and d != a:
                yield d
    
    def generate_third(d,a):
        for e,f in args_minima:
            if e == d and f == a:
                yield e
                
    product = []
    for a,b in args_minima:
        for d in generate_successors(a,b):
            for e in generate_third(d,a):
                triple = create_ordered_triple(a,b,e)
                if triple not in product:
                    product.append(triple)

    return np.array(product)

def main():
    '''
    Explore vertices of icosahedron
    '''
    rcParams['text.usetex'] = True
    start  = time()
    args = parse_args()
    Logger.create(f'{Path(args.logs)/Path(__file__).stem}{strftime('%Y%m%d%H%M%S')}.log')
 
    vertices = create_vertices()
    distances = create_distances(vertices)
    args_minima = np.argwhere(distances == distances.min())
    for i,j,k in create_triangles(args_minima):
        Logger.instance.info(f'i={i},j={j},k={k}')
        Logger.instance.info(f'i: {vertices[i]}')
        Logger.instance.info(f'j: {vertices[j]}')
        Logger.instance.info(f'k: {vertices[k]}')
        Logger.instance.info(f'D[{i},{j}]={distances[i,j]}')
        Logger.instance.info(f'D[{j},{k}]={distances[j,k]}')
        Logger.instance.info(f'D[{k},{i}]={distances[k,i]}')
    
    fig = figure(figsize=(12,12))
    fig.suptitle(Path(__file__).stem)
    ax1 = fig.add_subplot(1,1,1,projection='3d')
    ax1.scatter(vertices[:,0],vertices[:,1],vertices[:,2],c='b')
    for i,j in args_minima:
        ax1.plot([vertices[i,0],vertices[j,0]],[vertices[i,1],vertices[j,1]],[vertices[i,2],vertices[j,2]],c='r')
        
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
