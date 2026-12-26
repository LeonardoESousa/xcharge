import numpy as np
import random

class Particles:
    def __init__(self,species,initial):
        self.species  = species
        self.initial  = initial
        self.position = initial
        self.status   = 'alive'
        self.identity = random.uniform(0,5)
        self._report_lines = []
        self.texto    = ''
        self.process  = None
        self.destination  = None
        self.Dx = 0
        self.Dy = 0
        self.Dz = 0
        
    def move(self,local,system, displacement=None):
        old_position = self.position
        if displacement is None:
            displacement = system.edge_displacement(self.position, local)
        Dx, Dy, Dz = displacement
        self.Dx += Dx
        self.Dy += Dy
        self.Dz += Dz
        self.position = local
        system.update_position(self, old_position, local)
        

    def make_text(self,system,energies,causamortis):
        X,Y,Z = system.X, system.Y, system.Z  
        Mats  = system.mats 
        x, y, z  = X[self.position],Y[self.position],Z[self.position]
        mat = Mats[self.position]
        energy = energies[self.position]
        self.texto = f'TEMPO,{self.Dx:.0f},{self.Dy:.0f},{self.Dz:.0f},{self.species},{energy:.2f},{mat:.0f},{x:.0f},{y:.0f},{z:.0f},{causamortis},{self.status}'
        
    def stamp_time(self,system):
        if self.texto != '':
            texto = self.texto
            texto = texto.replace('TEMPO',f'{system.time:.12e}')
            age = system.time - self.birth_time
            self._report_lines.append(f'{texto},{age:.12e}\n')
            self.texto = ''
        
    def kill(self,causamortis,system,energies,result):
        #print(f'killing a {self.species}')
        self.status = result
        self.make_text(system,energies,causamortis)
        self.stamp_time(system)
        system.remove(self)
    
    def write(self):
        return ''.join(self._report_lines)

    @property
    def report(self):
        """Backward-compatible text view of the buffered particle report."""
        return ''.join(self._report_lines)

    @report.setter
    def report(self, value):
        self._report_lines = [value] if value else []


        
 
class Electron(Particles):
    def __init__(self,initial):
        Particles.__init__(self,'electron',initial) 
        self.charge = -1
        self.color  = "red"
        self.marker = "$e^-$"

class Singlet(Particles):
    def __init__(self,initial):
        Particles.__init__(self,'singlet',initial) 
        self.charge = 0
        self.color  = "orange"
        self.marker = "$S_1$"
        
class Triplet(Particles):
    def __init__(self,initial):
        Particles.__init__(self,'triplet',initial) 
        self.charge = 0
        self.color  = "green"
        self.marker = "$T_1$"

class Hole(Particles):
    def __init__(self,initial):
        Particles.__init__(self,'hole',initial) 
        self.charge = 1
        self.color  = "blue"
        self.marker = "$h^+$"

class Vacancy(Particles):
    def __init__(self,initial):
        Particles.__init__(self,'vacancy',initial) 
        self.charge = 0
        self.color  = "black"
        self.marker = "$V$"

class Interstitial(Particles):
    def __init__(self,initial):
        Particles.__init__(self,'interstitial',initial) 
        self.charge = 0
        self.color  = "purple"
        self.marker = "$I$"        

class Frenkelpair(Particles):
    def __init__(self,initial):
        Particles.__init__(self,'frenkelpair',initial) 
        self.charge = 0
        self.color  = "brown"
        self.marker = "$FP$"
        self.ghost_site = None
        self.origin_site = None

class Frenkelpair0(Particles):
    def __init__(self,initial):
        Particles.__init__(self,'frenkelpair0',initial) 
        self.charge = 0
        self.color  = "yellow"
        self.marker = "$FP0$"
        self.ghost_site = None
        self.origin_site = None

class Frenkelpair2(Particles):
    def __init__(self,initial):
        Particles.__init__(self,'frenkelpair2',initial) 
        self.charge = 0
        self.color  = "gray"
        self.marker = "$FP2$"
        self.ghost_site = None
        self.origin_site = None

class I2(Particles): #two interstitial forming I2
    def __init__(self,initial):
        Particles.__init__(self,'I2',initial) 
        self.charge = 0
        self.color  = "magenta"
        self.marker = "$I2$"
        self.ghost_site = None
        self.origin_site = None

class Ghost(Particles):
    def __init__(self,initial):
        Particles.__init__(self,'ghost',initial) 
        self.charge = 0
        self.color  = None
        self.marker = None
