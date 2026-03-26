DinamicalAnalysis

Librería de Python para el análisis de sistemas dinámicos no lineales.

Sistema dinámico como objeto en programación

La motivación detrás de este proyecto es desarrollar una nueva librería de programación basada en el lenguaje Python para el análisis de sistemas dinámicos, con la capacidad de expandirse para cualquier tipo de sistema que conste de tres ecuaciones diferenciales. Esto ofrece la ventaja de tener un mayor control sobre los parámetros en los cálculos numéricos y la presentación de resultados.

La nueva librería llamada DinamicalAnalysis se fundamenta principalmente en dos herramientas esenciales: SymPy y NumPy. Cada una de estas bibliotecas proporciona ventajas significativas en el análisis tanto numérico como analítico de sistemas dinámicos.

NumPy: Tiene como función principal facilitar la manipulación eficiente de estructuras de datos multidimensionales, como matrices y arreglos, así como la ejecución de operaciones matemáticas de alto rendimiento. Optimiza los largos cálculos numéricos mediante operaciones vectorizadas y gestión eficiente de memoria.

SymPy: Es una biblioteca dedicada a la matemática simbólica. Su propósito principal es proporcionar herramientas para realizar cálculos simbólicos, donde las variables son tratadas como símbolos algebraicos en lugar de valores numéricos concretos.

Una ventaja considerable de utilizar el lenguaje de programación Python radica en su naturaleza de código abierto, lo que significa que es gratuito y accesible para cualquier persona.

Resumen de capacidades

Mientras que NumPy se encarga de las aproximaciones numéricas, SymPy se dedica a realizar cálculos simbólicos para obtener resultados analíticos. Esto incluye:

Determinación de puntos fijos.

Realización de linealizaciones (Matrices Jacobianas).

Cálculo de polinomios característicos.

Apoyo en aproximaciones para el cálculo de variedades centrales.

Instalación

La librería se encuentra registrada en el sistema de gestión de paquetes de Python (pip). Para instalarla, ejecute:

pip install DinamicalAnalysis


Al realizar la ejecución de este comando, se obtiene una copia exacta del código desarrollado para el análisis de sistemas de tres ecuaciones diferenciales.

Estructura de la Clase Principal: RocardSystem

Para crear un objeto de programación, primero es necesario determinar todas las propiedades que dicho objeto necesita al inicializarse. El objeto RocardSystem se inicializa con los siguientes argumentos:

X_0: Parámetros de condición inicial.

t: Intervalo de tiempo de simulación.

N: Número de iteraciones para la simulación.

eta, epsilon, omega: Parámetros del sistema analizados.

La inicialización se distingue por la función def __init__. Los valores predeterminados son: X_0 = np.zeros((3,1)), t = [0,50], N = 1000, eta = -1.3, epsilon = 0.5 y omega = 2.

import sympy as sp
import numpy as np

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
        
        # Vector de variables simbólicas
        self.X = sp.Matrix([self.x, self.y, self.z])

        # Parámetros
        self.eta , self.ep, self.w = sp.symbols('eta,epsilon,omega')

        # Valores numéricos de parametros
        self.parameters = {self.eta: eta, self.ep : epsilon, self.w : omega}

        # Punto inicial para integración numérica
        self.X_0 = np.reshape(X_0, (3,1))
        
        # Ecuación diferencial componente a componente
        self.X_dot = -self.w*(self.ep*self.x + self.w*self.y + self.w*self.z)
        self.Y_dot = self.w*(self.ep + self.eta*(1-self.z**2-self.x**2/self.w**2))*self.z
        self.Z_dot = 1.*self.x
        
        # Vector diferencial
        self.F = sp.Matrix([self.X_dot, self.Y_dot, self.Z_dot])

        # linealización del sistema
        self.J = sp.simplify(self.F.jacobian(self.X))


Actualización de parámetros

La librería permite actualizar los parámetros una vez creado el objeto:

def update_parameters(self, eta=None, epsilon=None, omega=None):
    if eta is not None:
        self.parameters[self.eta] = eta
    if epsilon is not None:
        self.parameters[self.ep] = epsilon
    if omega is not None:
        self.parameters[self.w] = omega


Objeto Anidado y Modularidad

Dentro de la inicialización se crea un objeto anidado Calcular para realizar el análisis cualitativo (puntos fijos, linealización y polinomios característicos) de forma organizada.

# Inicialización del objeto anidado dentro de RocardSystem
self.calcular = self.Calcular(self)

### Propiedades cualitativas ###
self.puntos_fijos = self.calcular.puntos_fijos()
self.lin = self.calcular.linealizacion()
self.pol_carac = self.calcular.pol_carac()
self.X_t = self.calcular.RK4()


La clase Calcular permite el acceso a la instancia superior:

class Calcular:
    def __init__ (self, instancia):
        self.info = instancia


Funciones de Análisis

La librería incluye funciones para:

Puntos Fijos: Con opción de cálculo general (simbólico) o numérico.

Linealización: Evaluación de la matriz Jacobiana en los puntos fijos.

Polinomios Característicos: Cálculo de la estabilidad simbólica.

RK4: Integración numérica mediante el método de Runge-Kutta de cuarto orden, con detección de picos máximos y control de divergencia (infinito).

Ejemplo de Uso

import DinamicalAnalysis as DA
import numpy as np

# Definición de condiciones iniciales
X_0 = np.array([[ 0.3, -0.3, -0.3], 
                [ -0.05,  0.05, -0.05],
                [    0,    0,    0]])

# Configuración de simulación
t = [0,40]
N = 40000
max_value = 10

# Creación del sistema
sistema1 = DA.RocardSystem(X_0 = X_0[:,0] , t = t, N = N, epsilon = 0.5, eta = -1.3, omega = 2.)

# Acceso a resultados
print(sistema1.F) # Función vectorial
print(sistema1.J) # Jacobiana general

# Análisis cualitativo
sistema1.calcular.puntos_fijos()
sistema1.linealizacion()
sistema1.calcular.pol_carac()

# Simulación numérica
solucion = sistema1.calcular.RK4(max_value = max_value)


Resultados Esperados

Función vectorial


$$\begin{bmatrix} - \omega \left(\epsilon x + \omega y + \omega z\right) \\ \omega z \left(\epsilon + \eta \left(- z^{2} + 1 - \frac{x^{2}}{\omega^{2}}\right)\right) \\ 1.0 x \end{bmatrix}$$

Jacobiano de la función vectorial


$$\begin{bmatrix} - \epsilon \omega & - \omega^{2} & - \omega^{2} \\ - \frac{2 \eta x z}{\omega} & 0 & \epsilon \omega - 3 \eta \omega z^{2} + \eta \omega - \frac{\eta x^{2}}{\omega} \\ 1.0 & 0 & 0 \end{bmatrix}$$

Puntos fijos


$$( 0.0, 0.0, 0.0), ( 0.0, - \sqrt{\frac{\epsilon + \eta}{\eta}}, \sqrt{\frac{\epsilon + \eta}{\eta}}), ( 0.0, \sqrt{\frac{\epsilon + \eta}{\eta}}, - \sqrt{\frac{\epsilon + \eta}{\eta}})$$

Polinomios Característicos


$$\operatorname{PurePoly}( 1.0 \lambda^{3} + 1.0 \lambda^{2} + 4.0 \lambda - 6.4, \lambda, domain=\mathbb{R} )$$

$$\operatorname{PurePoly}( 1.0 \lambda^{3} + 1.0 \lambda^{2} + 4.0 \lambda + 12.8, \lambda, domain=\mathbb{R} )$$

Muestra de Integración Numérica


$$\begin{bmatrix} 3.0000\times 10^{-01} & 2.9988\times 10^{-01} & \dots & -1.5559\times 10^{+00} \\ -5.0000\times 10^{-02} & -5.0000\times 10^{-02} & \dots & 1.6256\times 10^{-01} \\ 0.0000\times 10^{00} & 2.9994\times 10^{-04} & \dots & 8.6628\times 10^{-02} \end{bmatrix}$$
