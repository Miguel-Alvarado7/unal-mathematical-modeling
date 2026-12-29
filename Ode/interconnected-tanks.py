import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
#instancia caudales dados por el problema
q0,q1,q2,q3 = 0.3,1.5,1.8,0.6
#Calcula los caudales internos del sistema
def calculaQ_abc(q0,q1,q2,q3):
  a=32/5*q0+32/5*q1+28/5*q2-24/5*q3
  b=24/5*q0+24/5*q1+26/5*q2-18/5*q3
  c=4*(q0+q1+q2-q3)
  return a,b,c
# convierte medidas a sistema internacional
def Lmin_to_m3s(a):
    return a * 1e-3 / 60.0
# Caudales (L/min -> m^3/s) SI
Q0 = Lmin_to_m3s(q0)
Q1 = Lmin_to_m3s(q1)
Q2 = Lmin_to_m3s(q2)
Q3 = Lmin_to_m3s(q3)
qa,qb,qc = calculaQ_abc(q0,q1,q2,q3)
QA = Lmin_to_m3s(qa)
QB = Lmin_to_m3s(qb)
QC = Lmin_to_m3s(qc)

# Volúmenes de los tanques (m^3) ---
V1, V2, V3 = 1.0, 1.2, 1.5

#Entradas de concentración ---
def s0(t): return 0.0
def s1(t): return 25.0 * (2.0 + np.sin(0.003491*t) + 0.3*np.sin(0.005236*t))
def s2(t): return 6.25

# Datos de solubilidad (kg/m^3) --
Tmp = np.array([0.0, 25.0, 75.0, 100.0])#Temperaturas
Solu = np.array([1790.0, 2110.0, 3400.0, 4870.0])#solubilidad conocida en dicha temperatura

# Ajuste polinómico de 2 grado
coefs = np.polyfit(Tmp, Solu, 2)
def solubility(T_c):
    return np.polyval(coefs, T_c)

# --- Ecuaciones del modelo ---
# Sistema homogéneo, no forzado ---
def pendientesNF(t, c):
    c1, c2, c3 = c
    dc1 = (0 + 0 + 0.5*QB*c2 + 0.75*QC*c3 - QA*c1) / V1
    dc2 = (0 + 0.75*QA*c1 - QB*c2) / V2
    dc3 = (0.25*QA*c1 + 0.5*QB*c2 - (Q3+QC)*c3) / V3
    return np.array([dc1, dc2, dc3])
#Sistema con ingreso de concentracioens externas
def pendientesForzadas(t, c):
    c1, c2, c3 = c
    dc1 = (Q0*s0(t) + Q1*s1(t) + 0.5*QB*c2 + 0.75*QC*c3 - QA*c1) / V1
    dc2 = (Q2*s2(t) + 0.75*QA*c1 - QB*c2) / V2
    dc3 = (0.25*QA*c1 + 0.5*QB*c2 - (Q3+QC)*c3) / V3
    return np.array([dc1, dc2, dc3])

# --- Control de solubilidad y residuo ---
def apply_solubility_and_residue(c_vec, R_vec, V_vec, T_vec):
    c = c_vec.copy()
    R = R_vec.copy()
    V = np.array(V_vec)
    T = np.array(T_vec)
    S = solubility(T)
    m_d = c * V
    m_sat = S * V

    # Sobresaturación -> precipita
    oversat = m_d > m_sat
    if np.any(oversat):
        excess = m_d[oversat] - m_sat[oversat]
        R[oversat] += excess
        c[oversat] = S[oversat]

    # Sub-saturación y hay residuo -> disuelve
    undersat = (m_d < m_sat) & (R > 0)
    if np.any(undersat):
        capacity = m_sat[undersat] - m_d[undersat]
        dissolve = np.minimum(R[undersat], capacity)
        R[undersat] -= dissolve
        c[undersat] += dissolve / V[undersat]

    return c, R

# --- Integradores ---
def euler_forward(f, c0, t0, tf, dt, V_vec, T_vec):
    N = int(np.floor((tf - t0)/dt))
    t = np.linspace(t0, tf, N+1)
    C = np.zeros((N+1, len(c0)))
    R = np.zeros(len(c0))  # residuos iniciales
    C[0,:] = c0
    for k in range(N):
        C[k+1,:] = C[k,:] + dt * f(t[k], C[k,:])#Aplicaación del método
        #Corrección con límite de solubilidad
        C[k+1,:], R = apply_solubility_and_residue(C[k+1,:], R, V_vec, T_vec)
    return t, C, R 

def rk4(f, c0, t0, tf, dt, V_vec, T_vec):
    N = int(np.floor((tf - t0)/dt))
    t = np.linspace(t0, tf, N+1)
    C = np.zeros((N+1, len(c0)))
    R = np.zeros(len(c0))  # residuos iniciales
    C[0,:] = c0
    for k in range(N):
        k1 = f(t[k], C[k,:])
        k2 = f(t[k] + dt/2, C[k,:] + dt/2*k1)
        k3 = f(t[k] + dt/2, C[k,:] + dt/2*k2)
        k4 = f(t[k] + dt, C[k,:] + dt*k3)
        C[k+1,:] = C[k,:] + (dt/6)*(k1 + 2*k2 + 2*k3 + k4)#Aplicación del método
        #Corrección de concentraciones con límite de solubilidad
        C[k+1,:], R = apply_solubility_and_residue(C[k+1,:], R, V_vec, T_vec)
    return t, C, R

# parámetros de Simulación ---
c0 = np.array([20.0, 5.0, 0.0])  # condiciones iniciales
# Temperaturas de los tanques (°C)
T_vec = np.array([25.0, 25.0, 25.0])  # Temperaturas de operación en cada tanque
t0, tf, dt = 0.0, 80*3600.0, 1.0  # número de horas es lo que multiplica al 3600, paso 1s

#Resultados sistema homogéneo
t_rk4h, C_rk4h, R_rk4h = rk4(pendientesNF, c0, t0, tf, dt, [V1,V2,V3], T_vec)
t_efh,  C_efh,  R_efh  = euler_forward(pendientesNF, c0, t0, tf, dt, [V1,V2,V3], T_vec)
#Resultados sistema no homogéneo
t_rk4, C_rk4, R_rk4 = rk4(pendientesForzadas, c0, t0, tf, dt, [V1,V2,V3], T_vec)
t_ef,  C_ef,  R_ef  = euler_forward(pendientesForzadas, c0, t0, tf, dt, [V1,V2,V3], T_vec)

# Graficas de resultados
#Sistema sin forzamiento (homogéneo)
plt.figure(figsize=(10,6))
plt.plot(t_efh/3600, C_efh[:,0], 'r--', alpha=0.6, label="c1 Euler")
plt.plot(t_efh/3600, C_efh[:,1], 'g--', alpha=0.6, label="c2 Euler")
plt.plot(t_efh/3600, C_efh[:,2], 'b--', alpha=0.6, label="c3 Euler")
plt.xlabel("Tiempo [h]")
plt.ylabel("Concentración [kg/m³]")
plt.title("Resultado con método Euler")
plt.legend()
plt.grid(True)
plt.show()

plt.figure(figsize=(10,6))
plt.plot(t_rk4h/3600, C_rk4h[:,0], 'r', label="c1 RK4")
plt.plot(t_rk4h/3600, C_rk4h[:,1], 'g', label="c2 RK4")
plt.plot(t_rk4h/3600, C_rk4h[:,2], 'b', label="c3 RK4")
plt.xlabel("Tiempo [h]")
plt.ylabel("Concentración [kg/m³]")
plt.title("Resultado con método RK4")
plt.legend()
plt.grid(True)
plt.show()

#Método euler forward
plt.figure(figsize=(10,6))
plt.plot(t_ef/3600, C_ef[:,0], label='C1(t)-EF')
plt.plot(t_ef/3600,  C_ef[:,1],  label='C2(t)-EF', linestyle=':')
plt.plot(t_ef/3600,  C_ef[:,2],  label='C3(t)-EF', linestyle=':')
plt.xlabel("tiempo [h]"); plt.ylabel("Concentración [kg/m³]")
plt.title("Método EF")
plt.legend(); plt.grid(True)
plt.show()

#Método rK4 
plt.figure(figsize=(10,6))
plt.plot(t_rk4/3600, C_rk4[:,0], label='C1(t)-RK4')
plt.plot(t_rk4/3600,  C_rk4[:,1],  label='C2(t)-RK4', linestyle=':')
plt.plot(t_rk4/3600,  C_rk4[:,2],  label='C3(t)-RK4', linestyle=':')
plt.xlabel("Time [h]"); plt.ylabel("c(t) [kg/m³]")
plt.title("Resultados con método RK4")
plt.legend(); plt.grid(True)
plt.show()

#Diagramas de fase 2D------
plt.figure(figsize=(10,6))
plt.plot(C_rk4[:,0], C_rk4[:,1], label='RK4')
plt.plot(C_ef[:,0],  C_ef[:,1],  label='Euler-Fwd', linestyle='--')
plt.xlabel("c1 [kg/m³]"); plt.ylabel("c2 [kg/m³]")
plt.title("Fase: c1 vs c2")
plt.legend(); plt.grid(True)
plt.show()

plt.figure(figsize=(10,6))
plt.plot(C_rk4[:,0], C_rk4[:,2], label='RK4')
plt.plot(C_ef[:,0],  C_ef[:,2],  label='Euler-Fwd', linestyle='--')
plt.xlabel("c1 [kg/m³]"); plt.ylabel("c3 [kg/m³]")
plt.title("Fase: c1 vs c3")
plt.legend(); plt.grid(True)
plt.show()

plt.figure(figsize=(10,6))
plt.plot(C_rk4[:,1], C_rk4[:,2], label='RK4')
plt.plot(C_ef[:,1],  C_ef[:,2],  label='Euler-Fwd', linestyle='--')
plt.xlabel("c2 [kg/m³]"); plt.ylabel("c3 [kg/m³]")
plt.title("Fase: c2 vs c3")
plt.legend(); plt.grid(True)
plt.show()

#Diagrama de fase en 3D-----
fig = plt.figure(figsize=(10,6))
ax = fig.add_subplot(111, projection='3d')
ax.plot(C_rk4[:,0], C_rk4[:,1], C_rk4[:,2], label="RK4")
ax.plot(C_ef[:,0],  C_ef[:,1],  C_ef[:,2],  label="Euler-Fwd", linestyle='--')
ax.set_xlabel("c1 [kg/m³]"); ax.set_ylabel("c2 [kg/m³]"); ax.set_zlabel("c3 [kg/m³]")
ax.set_title("Trayectoria 3D (c1,c2,c3)")
ax.legend()
plt.show()

print("Residuos finales (kg) con RK4:", R_rk4)
print("Residuos finales (kg) con EF:", R_ef)