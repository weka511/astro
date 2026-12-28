#!/usr/bin/env python

# Copyright (C) 2019-2026 Greenweaves Software Limited

# This is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

# This software is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.

# You should have received a copy of the GNU General Public License
# along with this software.  If not, see <http://www.gnu.org/licenses/>

'''
Orbital calculations to support exercises, based on
Murray and Dermott, Solar System Dynamics, Sections 2.3, 2.4, and 2.8
'''
from unittest import TestCase,main
import numpy as np
from julian import Calendar

__version__ = '1.1'
__author__ = 'Simon Crase'


class Constants:
    DAYS_PER_CENTURY = 36525
    
def rotate3D(omega=0,I=0,Omega=0):
    '''
    Rotate coordinates in 3D: MS 2.119, 2.120, & 2.121

    Parameters:
        omega  Argument of pericentre
        I      Inclination       
        Omega  Longitude of ascending node
    '''
    def create_P1(omega):
        '''
        Rotation about z-axis, used for both omega and Omega
        '''
        c = np.cos(omega.item())
        s = np.sin(omega.item())
        return np.array([[c, -s, 0],
                         [s,  c, 0],
                         [0,  0, 1]])
    
    def create_P2(I):
        '''
        Rotation about x-axis
        '''
        c = np.cos(I.item())
        s = np.sin(I.item())   
        return np.array([[1, 0, 0],
                         [0, c, -s], 
                         [0, s, c]])
   
    return np.matmul(create_P1(Omega),
                     np.matmul(create_P2(I), 
                               create_P1(omega)))

def get_XYZ(omega=0,I=0,Omega=0,f=0,r=1):
    '''
    Calculate position of particle in 3D: MD 2.122

    Parameters:
        omega  Argument of pericentre (radians)
        I      Inclination (radians)
        Omega  Longitude of ascending node (radians)
        f      True anomaly
        r      radius
    '''
    #cos_Omega = np.cos(Omega)
    #sin_Omega = np.sin(Omega)
    #cos_I = np.cos(I)
    #sin_I = np.sin(I)
    #cos_omega_f = np.cos(omega + f)
    #sin_omega_f = np.sin(omega + f)
    return r*np.array([
                    np.cos(Omega)*np.cos(omega + f) - np.sin(Omega)*np.sin(omega + f)*np.cos(I),
                    np.sin(Omega)*np.cos(omega + f) + np.cos(Omega)*np.sin(omega + f)*np.cos(I),
                    np.sin(omega + f)*np.sin(I)
    ])


def get_mean_longitude(T=0,lambda0=34.40438,lambda_dot=557078.35,Nr=8):
    '''
    Calculate mean longitude: MD A.19

    Parameters:
          T          Number of Julian centuries since start of epoch
          lambda0    mean longitude at T = 0 in np.degrees
          lambda_dot Rate of change of mean longitude in arc seconds per century 
          Nr
   
    Returns: mean longitude in radians
    '''
    return np.radians(lambda0 + (lambda_dot/3600 + 360 * Nr) *T)

def get_eccentricity(T=0,e0=0.04839266,e_dot=-12280/1e8):
    '''
    Calculate eccentricity: MD A.15

    Parameters:
        T        Number of Julian centuries since start of epoch
        e0       Eccentricity at t=0
        e_dot    Time derivative of Eccentricity at t=0
    '''
    return e0 + e_dot * T


def get_semimajor_axis(T=0,a0=5.20336301,a_dot=60377/1e8):
    '''
    Calculate semi-major axis: MD A.14
    
     Parameters:
         T        Number of Julian centuries since start of epoch
         a0       Semi-major axis at start of epoch
         a_dot
    '''
    return a0 + a_dot * T

def get_longitude_of_perihelion(T=0,varpi0=14.75385,varpi_dot=839.93):
    '''
    Calculate longitude of perihelion:  MD A.17

    Parameters:
        T          Number of Julian centuries since start of epoch
        varpi0     Longitude at start of epoch
        varpi_dot
    '''
    return np.radians(varpi0 + varpi_dot * T / 3600)

def get_true_anomaly(e=0,E=0,N=1000,atol=1e-12):
    '''
    Solve equation 2.43 by the Newton-Raphson method to estimate f.

    Parameters: 
        E    Eccentric anomally
        e    Eccentricity
        N    Maximum number of iterations
        atol function raises ValueError if correction still exceeds atol after N iterations
    '''
    cos_f = (np.cos(E) - e)/(1 - e*np.cos(E))
    f = E  # E and F should be in same quadrant, so use E as starting value
    for i in range(N):
        if abs(f) < atol: return f
        correction = (np.cos(f)-cos_f)/np.sin(f)
        f += correction
        if (abs(correction) < atol): return f
        
    raise ValueError(f'Correction {correction} is still greater than {atol} after {N} iterations.')       

def get_xy(T=0,lambdaT=0,e=0.0484007,a=5.20332,varpi = 14.7392):
    '''
    Compute 2D position using 2.41

    Parameters:
        T          Number of Julian centuries np.since start of epoch
        lambdaT    Mean longitude in radians
        e          eccentricity
        a          Semi-major axis
        var        longitude of perihelion in radians
    '''
    M = lambdaT - varpi # Murray and Dermott: paragraph before 2.123
    E = get_eccentric_anomaly(e=e,M=M)
    return a * (np.cos(E) - e),a * np.sqrt(1 - e*e)*np.sin(E)

def get_eccentric_anomaly(e=0,M=0,rel_tol=1e-7, abs_tol=1e-9,N=10000,k=0.85):
    '''
    Calculate eccentric anomaly by solving Kepler's equation - 2.52

    Parameters:
        e          Eccentricty of orbit
        M          Mean anomaly
        rel_tol    Relatave tolerance
        abs_tol    Used to assess correction: raises ValueError 
                   if correction still exceeds tolerance after N iterations
        N          Maximum number of iterations
        k          Parameter used in Danby's starting value - MD 2.64
    '''
   
    E = M + np.sign(np.sin(M) * k * e)  # Danby's starting value - MD 2.64
    
    for i in range(N):
        correction = (E - e * np.sin(E) - M)/(1 - e * np.cos(E))
        if np.isclose(correction,0,rtol=rel_tol,atol=abs_tol): return E
        E -= correction
        
    allowable = max(rel_tol * abs(correction), abs_tol)    
    raise ValueError(f'Correction {correction} is still greater than {allowable} after {N} iterations.')

def generate_times(From=0,To=10,Incr=1,Epoch=2451545.0):
    '''
    Generator used for iterating over times

         From        Starting time (Julian days)
         To          End time (Julian days)
         Incr        Interval from one sample to the next
    '''
    t = From
    while t < To + Incr:
        yield t,(t - Epoch)/Constants.DAYS_PER_CENTURY
        t += Incr


def create_orbit(planet,
                 lambda_dot = 1293740.63,
                 Nr = 99,
                 From = 0,
                 To = 10,
                 Incr = 1,
                 is2D = False):
    '''
    Calculate positions in orbit

     Parameters:
         planet      Elements for planet
         lambda_dot  Used to calculate mean longitude
         Nr          Used to calculate mean longitude
         From        Starting time (Julian centuries)
         To          End time (Julian centuries)
         Incr        Interval from one sample to the next
         is2D        Used to force a 2D calculcation
    '''
    a = planet['a']
    e = planet['e']
    I = planet['I'] if not is2D else 0
    varpi = planet['varpi']
    Omega = planet['Omega']
    lambda0 = planet['lambda0']
 
    Xs = []
    Ys = []
    Zs = []
    ts = []
    Rotation = rotate3D(omega=np.radians(varpi - Omega), #MD 2.118
                       I=np.radians(I),
                       Omega=np.radians(Omega))

    for t,T in generate_times(From=From,To=To,Incr=Incr):
        lambdaT = get_mean_longitude(T,lambda0=lambda0,lambda_dot=lambda_dot,Nr=Nr)        
        x,y = get_xy(T=T,lambdaT=lambdaT,e=e,a=a,varpi=np.radians(varpi))
        
        try:     # This is a workaround for whether data ws hard coded or read by pandas
            xy = np.array([x,y,0]).T
        except ValueError:
            xy = np.array([x.item(),y.item(),0]).T
        W = np.matmul(Rotation,xy)
        Xs.append(W[0])
        Ys.append(W[1])
        Zs.append(W[2])
        ts.append(t)

    return (Xs,Ys,Zs,ts)


def is_minimum(a,b,c):
    '''
    Verify that value is a minimum, i.e. a > b < c

    Parameters:
       a     One limit
       b     Value to be tested
       c     Other limit

    Returns: 
        True iff b is less than both a and c
    '''
    return a > b and b < c


def get_distance(x0,y0,z0,x1,y1,z1):
    '''
    Get Euclidean distance between two points
    
    Params:
        x0    X coordinate of one point
        y0    Y coordinate of one point
        z0    Z coordinate of one point
        x1    X coordinate of the other point
        y1    Y coordinate of the other point
        z1    Z coordinate of the other point
    '''
    P0 = np.array([x0,y0,z0])
    P1 = np.array([x1,y1,z1])
    return np.linalg.norm(P0-P1)

def get_mean_anomaly(deltaT,n,offset=0):
    '''
    Calculate mean anomaly at specified time
    '''
    return offset + n * deltaT/(Constants.DAYS_PER_CENTURY/100)
       
class TestJupiter(TestCase):
    '''
    Unit tests for orbital.py
    '''
    def test_rotate3D(self):
        '''
        This test uses Murray & Dermott (2.124)
        '''
        rotation = rotate3D(omega=np.radians(14.7392 -100.535 ),I=np.radians(1.30537),Omega=np.radians(100.535))
        self.assertAlmostEqual(0.966839,   rotation[0][0], places=5)
        self.assertAlmostEqual(-0.254401,  rotation[0][1], places=6)
        self.assertAlmostEqual(0.0223971,  rotation[0][2], places=6)
        self.assertAlmostEqual(0.254373,   rotation[1][0], places=5)
        self.assertAlmostEqual(0.967097,   rotation[1][1], places=6)
        self.assertAlmostEqual(0.00416519, rotation[1][2], places=6)
        self.assertAlmostEqual(-0.0227198, rotation[2][0], places=6)
        self.assertAlmostEqual(0.00167014, rotation[2][1], places=7)
        self.assertAlmostEqual(0.99974,    rotation[2][2], places=6)
          
    def test_get_XYZ(self):
        '''
        This test is based on the Jupiter example in Murray & Dermott Section 2.8 
        '''
        a = 5.20332
        e = 0.0484007
        T0 = 2451545.0
        T1 = 2449256.189
        T = (T1 - T0)/Constants.DAYS_PER_CENTURY
        self.assertAlmostEqual(-0.06266423,T,places=10)
        E = get_eccentric_anomaly(e=e,M=np.radians(189.495))
        self.assertAlmostEqual(np.radians(189.059),E,places=4)
        E = np.radians(189.059)
        x = a*(np.cos(E)-e)
        y = a*np.sqrt(1-e**2)*np.sin(E)
        r = a*(1-e*np.cos(E))
        self.assertAlmostEqual(-5.39027,x,places=4)
        self.assertAlmostEqual(-0.818277,y,places=4)
        f = 2 * np.atan(np.sqrt((1+e)/(1-e))*np.tan(E/2))
        #f = get_true_anomaly(e=e,E=E)
        X,Y,Z = get_XYZ(omega=np.radians(14.7392 -100.535 ),I=np.radians(1.30537),Omega=np.radians(100.535),r=r,f=f)
        self.assertAlmostEqual(-5.00336, X, places=4)
        self.assertAlmostEqual(-2.16249, Y, places=4)
        self.assertAlmostEqual(0.121099, Z, places=4)

    def test_get_T(self):
        self.assertAlmostEqual(-0.06266423,(2449256.189-2451545.0)/Constants.DAYS_PER_CENTURY) # check Julian centuries
        
    def test_get_mean_longitude(self):
        self.assertAlmostEqual(np.radians(204.234),get_mean_longitude(T=-0.06266423)%(2*np.pi),places=3)
        
    def test_get_xy(self):
        x,y = get_xy(T = -0.06266423,
                     lambdaT = get_mean_longitude(T=-0.06266423),
                     e = get_eccentricity(T=-0.06266423),
                     a = get_semimajor_axis(-0.06266423),
                     varpi = get_longitude_of_perihelion(-0.06266423))
        self.assertAlmostEqual(-5.39027,x,places=5)
        self.assertAlmostEqual(-0.818277,y,places=5)
        
    def test_eccentricty(self):
        self.assertAlmostEqual(0.0484007,
                               get_eccentricity(T=-0.06266423),places=6)
        
    def test_semimajor_axis(self):
        self.assertAlmostEqual(5.20332,
                               get_semimajor_axis(T=-0.06266423),places=4)
        
    def test_get_longitude_of_perihelion(self):
        self.assertAlmostEqual(np.radians(14.7392),
                               get_longitude_of_perihelion(T=-0.06266423),
                               places=4)        
           
class TestKepler(TestCase):
 
    def test_kepler_inverse(self):
        '''
        Verify solution to Kepler's equation for a range of parameters
        '''
        N = 25
        for i in range(N):
            mean_anomaly = 2 * np.pi /N
            E  = get_eccentric_anomaly(e=0.205635,M=mean_anomaly)
            M  = E - 0.205635 * np.sin(E)
            self.assertAlmostEqual(mean_anomaly,M)
        
    def test_kepler_jupiter(self):
        '''
        See paragraph before MD 2.123
        '''
        self.assertAlmostEqual(np.radians(189.059),
                               get_eccentric_anomaly(
                                   M=np.radians(189.495),
                                   e=0.0484007),
                               places=4)
        
class TestOrbit(TestCase):
    
    def test_perihelion(self):
        '''
        see https://www.timeanddate.com/astronomy/perihelion-aphelion-solstice.html 
        '''
        Xs,Ys,Zs,Ts = create_orbit({ 'a':1.00000011, 'e':0.01671022, 'I':0.00005, 'varpi':102.94719, 
                                     'Omega':348.93936, 'lambda0':100.46435},
                                   lambda_dot = 1293740.63,
                                   Nr = 99,
                                   From = Calendar.get_julian_date(2018,12,31),
                                   To = Calendar.get_julian_date(2019,12,31),
                                   Incr = 1)
        
        solar_distances = [get_distance(Xs[i],Ys[i],Zs[i],0,0,0) for i in range(len(Ts))]
        
        minima = [i for i in range(1,len(solar_distances)-1)
                  if is_minimum(solar_distances[i-1],
                                solar_distances[i],
                                solar_distances[i+1])]
        Y,M,D = Calendar.get_calendar_date(Ts[minima[0]])
        
        self.assertEqual(1,len(minima))
        self.assertEqual(2019,Y)
        self.assertEqual(1,M)
        self.assertEqual(3.5,D)
 
if __name__=='__main__':   
    main()