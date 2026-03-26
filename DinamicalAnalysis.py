import sympy as sp
import numpy as np
from tbcontrol.symbolic import routh

from IPython.core.interactiveshell import InteractiveShell
InteractiveShell.ast_node_interactivity = "all"


    

class RocardSystem:
    
    def __init__ (self, X_0 = np.zeros((3,1)), t = [0,50], N = 1000, eta = -1.3 , epsilon = 0.5, omega = 2):
        
        # Configurar impresión del código simbólico
        sp.init_printing() 
        ### Generar las propiedades del objeto  ###        
        # Integración numérica RK4
        self.t = t
        self.N = N
        self.h = (t[1]-t[0])/N
        
        # Variables simbólicas
        self.x, self.y, self.z = sp.symbols('x,y,z')
        
        # Vector
        self.X = sp.Matrix([self.x, self.y, self.z])

        # Parametros
        self.eta , self.ep, self.w = sp.symbols('eta,epsilon,omega', real= True)

        # Valores Numéricos de parametros
        self.parameters = {self.eta: eta, self.ep : epsilon, self.w : omega}

        # punto inicial (¿Seria mejor región?)
        self.X_0 = np.reshape(X_0, (3,1))
        
        # Ecuación diferencial componente a componente
        self.X_dot = -self.w*(self.ep*self.x + self.w*self.y + self.w*self.z)
        self.Y_dot = self.w*(self.ep + self.eta*(1-self.z**2-self.x**2/self.w**2))*self.z
        self.Z_dot = 1.*self.x
        
        # Vector diferencial
        self.F = sp.Matrix([self.X_dot, self.Y_dot, self.Z_dot])

        # linealización del sistema
        self.J = sp.simplify(self.F.jacobian(self.X))

        # Subclases
        self.calcular = self.Calcular(self)

        ### Propiedades cualitativas
         
        ## puntos fijos
        self.puntos_fijos = self.calcular.puntos_fijos()
        ## linealización
        self.lin = self.calcular.linealizacion()
        ## Polinomio caracteristico
        self.pol_carac = self.calcular.pol_carac()

        ## Resolver el sistema con RK4 con los parámetros introducidos
        self.X_t = self.calcular.RK4()

        ## segun yo no lo necesito porque se crea al entrar a la función RK4()
        #self.maximos = np.zeros(self.X_t.shape)
    

    def update_parameters(self, eta=None, epsilon=None, omega=None):
        if eta is not None:
            self.parameters[self.eta] = eta
        if epsilon is not None:
            self.parameters[self.ep] = epsilon
        if omega is not None:
            self.parameters[self.w] = omega


    class Calcular:
        
        def __init__ (self, instancia):
            self.info = instancia
            
        def puntos_fijos(self, general = False):
    
            self.info.puntos_fijos = sp.solve(self.info.F, 
                                              self.info.x, 
                                              self.info.y, 
                                              self.info.z, simplify=True)
            puntos_fijos = sp.Matrix(self.info.puntos_fijos)
            
            if not general:
                self.info.puntos_fijos = puntos_fijos.subs( [(self.info.eta, self.info.parameters[self.info.eta]), 
                                                             (self.info.ep , self.info.parameters[self.info.ep] ), 
                                                             (self.info.w  , self.info.parameters[self.info.w]  ) ])
            
            return self.info.puntos_fijos

        def linealizacion(self, general = False):
            self.info.lin = 2*[None]

            self.info.puntos_fijos = sp.Matrix(self.puntos_fijos(general = general))
            
            for i in range(2):
                self.info.lin[i] = self.info.J.subs([
                    (n,punto) for n ,punto in zip([self.info.x ,self.info.y ,self.info.z] ,self.info.puntos_fijos[i,:])
                                              ])
                
            
            if not general:
                for i in range(2):
                    self.info.lin[i] = self.info.lin[i].subs([
                        (n,punto) for n ,punto in zip([self.info.eta ,self.info.ep ,self.info.w] ,self.info.parameters.values())
                                                        ])
            return self.info.lin

        def pol_carac(self):
            
            self.info.pol_carac = 2*[None]
            
            for i in range(2):
                self.info.pol_carac[i] = self.info.lin[i].charpoly()
            
            return self.info.pol_carac

        
        def RK4(self, maximos = False, max_value = 10**3):
            
            X = self.info.X_0
            t, N, h = self.info.t[0], self.info.N, self.info.h
            
            self.info.X_t = np.zeros((3,N))
            self.info.X_t[:,0] = X.flatten()

            F = self.info.F.subs([(n,param) for n,param in self.info.parameters.items()])
            F = sp.lambdify(self.info.X, F, "numpy")
            

            for i in range(1,N):

                
                if X[0] > max_value or X[1] > max_value or X[2] > max_value:
                    self.info.X_t = self.info.X_t[:,:i]
                    break
                
                k_1 = h*F(*X.flatten())
                k_2 = h*F(*(X + 1/2*k_1).flatten())
                k_3 = h*F(*(X + 1/2*k_2).flatten())
                k_4 = h*F(*(X +     k_3).flatten())

                
                X = X + 1/6*(k_1+2*k_2+2*k_3+k_4)

                
                self.info.X_t[:,i] = X.flatten()

                if i+1<N and maximos:
                    if i==1: self.info.maximos = np.zeros(self.info.X_t.shape)
                    if self.info.X_t[0,i-1] - self.info.X_t[0,i-2] > 0 and  self.info.X_t[0,i]- self.info.X_t[0,i-1]<0: 
                        self.info.maximos[0,i-1] = self.info.X_t[0,i-1]
                    
                    if self.info.X_t[1,i-1] - self.info.X_t[1,i-2] > 0 and  self.info.X_t[1,i]- self.info.X_t[1,i-1]<0: 
                        self.info.maximos[1,i-1] = self.info.X_t[1,i-1]

                    if self.info.X_t[2,i-1] - self.info.X_t[2,i-2] > 0 and  self.info.X_t[2,i]- self.info.X_t[2,i-1]<0: 
                        self.info.maximos[2,i-1] = self.info.X_t[2,i-1]

            return self.info.X_t
        







