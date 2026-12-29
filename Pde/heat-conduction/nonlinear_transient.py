
"""
Este código implementa el esquema Crank-Nicolson con linealización iterativa
para manejar los términos no-lineales de convección y radiación.

Desarrollo: Código base generado con asistencia de IA (Claude).
"""

import numpy as np
import matplotlib.pyplot as plt
import time


def build_physical_properties(nx, ny, x, y, params): #ASigna a cada nodo propiedades 
    rho = np.zeros((ny, nx))
    Cp = np.zeros((ny, nx))
    kappa = np.zeros((ny, nx))

    # Propiedades
    rho1, Cp1, k1 = params['rho1'], params['Cp1'], params['k1']
    rho2, Cp2, k2 = params['rho2'], params['Cp2'], params['k2']
    for j in range(ny):
        for i in range(nx):
            if x[i] <= 0.5:
                rho[j, i] = rho1
                Cp[j, i] = Cp1
                kappa[j, i] = k1
            else:
                rho[j, i] = rho2
                Cp[j, i] = Cp2
                kappa[j, i] = k2
    return rho, Cp, kappa


def idx(i, j, nx):
    return j * nx + i


def harmonic_single(a, b): #FUncion armonica para la transicion
    if a <= 0 or b <= 0:
        return 0.5 * (a + b)
    return 2.0 * a * b / (a + b)


def assemble_L_K(nx, ny, dx, dy, kappa, delta, bc_funcs, params): # Construccion de la matriz
    N = nx * ny
    L = np.zeros((N, N))
    K_const = np.zeros(N)

    for j in range(ny):
        for i in range(nx):
            p = idx(i, j, nx)
            k_center = kappa[j, i]

            # caras
            if i < nx - 1:
                k_e = harmonic_single(kappa[j, i], kappa[j, i + 1])
            else:
                k_e = k_center
            if i > 0:
                k_w = harmonic_single(kappa[j, i], kappa[j, i - 1])
            else:
                k_w = k_center
            if j < ny - 1:
                k_n = harmonic_single(kappa[j, i], kappa[j + 1, i])
            else:
                k_n = k_center
            if j > 0:
                k_s = harmonic_single(kappa[j, i], kappa[j - 1, i])
            else:
                k_s = k_center

            # Oeste
            if i > 0:
                L[p, idx(i - 1, j, nx)] += delta * k_w / dx ** 2
            else:
                bc_type, bc_val = bc_funcs.get(('x', 0, j), ('Neumann', 0.0))
                if bc_type == 'Dirichlet':
                    K_const[p] += delta * k_w / dx ** 2 * bc_val
                elif bc_type == 'Neumann':
                    g = bc_val
                    K_const[p] += delta * (k_w * g / dx)
                if bc_type != 'Dirichlet':
                    k_w = 0.0

            # Este
            if i < nx - 1:
                L[p, idx(i + 1, j, nx)] += delta * k_e / dx ** 2
            else:
                bc_type, bc_val = bc_funcs.get(('x', nx - 1, j), ('Neumann', 0.0))
                if bc_type == 'Dirichlet':
                    K_const[p] += delta * k_e / dx ** 2 * bc_val
                elif bc_type == 'Neumann':
                    g = bc_val
                    K_const[p] += delta * (k_e * g / dx)
                elif bc_type == 'Neumann_flux':

                    qflux = bc_val
                    # --- CORRECCIÓN (Error 3): Signo corregido a -= ---
                    # (Un qflux negativo (entrante) se vuelve positivo)
                    K_const[p] -= delta * (qflux / dx)
                if bc_type != 'Dirichlet':
                    k_e = 0.0

            # Sur
            if j > 0:
                L[p, idx(i, j - 1, nx)] += delta * k_s / dy ** 2
            else:
                bc_type, bc_val = bc_funcs.get(('y', 0, i), ('Neumann', 0.0))
                if bc_type == 'Dirichlet':
                    K_const[p] += delta * k_s / dy ** 2 * bc_val
                elif bc_type == 'Neumann':
                    g = bc_val
                    K_const[p] += delta * (k_s * g / dy)
                if bc_type != 'Dirichlet':
                    k_s = 0.0

            # Norte
            if j < ny - 1:
                L[p, idx(i, j + 1, nx)] += delta * k_n / dy ** 2
            else:
                bc_type, bc_val = bc_funcs.get(('y', ny - 1, i), ('Neumann', 0.0))
                if bc_type == 'Dirichlet':
                    K_const[p] += delta * k_n / dy ** 2 * bc_val
                elif bc_type == 'Neumann':
                    g = bc_val
                    K_const[p] += delta * (k_n * g / dy)
                if bc_type != 'Dirichlet':
                    k_n = 0.0

            # No hay vecino exterior en los bordes con flujo o intercambio prescrito.
            L[p, p] += -delta * (k_e + k_w) / dx ** 2 - delta * (k_n + k_s) / dy ** 2

    return L, K_const


def build_bc_funcs(nx, ny, x, y, params): #Aplica condiciones de frontera
    bc = {}
    T_top_left = params['T_top_left']
    qdot = params['qdot']
    hc = params['hc']  # coeficiente de convección

    # y = 1 (j = ny-1): para x in [0,0.5] Dirichlet T=350, para x>0.5 Neumann 0
    for i in range(nx):
        if x[i] <= 0.5:
            bc[('y', ny - 1, i)] = ('Dirichlet', T_top_left)
        else:
            bc[('y', ny - 1, i)] = ('Neumann', 0.0)

    # y = 0 (j = 0): convección para x<0.5, adiabática para x>=0.5
    for i in range(nx):
        if x[i] <= 0.5:
            bc[('y', 0, i)] = ('Convection', hc)  # convección en la mitad izquierda
        else:
            bc[('y', 0, i)] = ('Neumann', 0.0)    # adiabática en la mitad derecha

    # x = 0 (izquierda): convección en toda la pared
    for j in range(ny):
        bc[('x', 0, j)] = ('Convection', hc)

    for j in range(ny):
        bc[('x', nx - 1, j)] = ('Neumann_flux', qdot)

    return bc


def apply_dirichlet_rows(A, b, dirichlet_nodes, T_dir_values): #Forzar frontera de dirichlet
    for p, Tval in zip(dirichlet_nodes, T_dir_values):
        A[p, :] = 0.0
        A[p, p] = 1.0
        b[p] = Tval


def closest_index(point, x, y):
    px, py = point
    ix = np.argmin(np.abs(x - px))
    jy = np.argmin(np.abs(y - py))
    nx = len(x)
    return idx(ix, jy, nx)


def solve_time_dependent(params): # Funcion principal que resuelve el esquema 
    # Parámetros y malla
    Lx = params['Lx']
    Ly = params['Ly']

    dx = params['dx']
    dy = params['dy']
    nx = int(np.ceil(Lx / dx)) + 1
    ny = int(np.ceil(Ly / dy)) + 1

    dx = Lx / (nx - 1)

    dy = Ly / (ny - 1)

    x = np.linspace(0, Lx, nx)
    y = np.linspace(0, Ly, ny)


    # Propiedades físicas
    rho, Cp, kappa = build_physical_properties(nx, ny, x, y, params)
    delta = params['delta']
    hc = params['hc']

    eps = params['eps']
    sigma = params['sigma']
    Tinf = params['Tinf']

    # estado inicial
    T = np.full((ny, nx), params['T0'], dtype=float)

    # condiciones de frontera dict
    bc_funcs = build_bc_funcs(nx, ny, x, y, params)

    # Construir L_K y K_const (operador de CONDUCCIÓN)
    L_K, K_const = assemble_L_K(nx, ny, dx, dy, kappa, delta, bc_funcs, params)

    N = nx * ny
    Mvec = (rho * Cp * delta).ravel()

    
    # Dos caras de la placa (ec. 32), más los cantos expuestos al ambiente.
    hc_vec = np.full(N, 2.0 * hc)
    eps_vec = np.full(N, 2.0 * eps)

    # Frontera x=0 (Izquierda)
    for j in range(ny):
        key = ('x', 0, j)

        if key in bc_funcs and bc_funcs[key][0] == 'Convection':
            p = idx(0, j, nx)
            hc_vec[p] += hc * delta / dx
            eps_vec[p] += eps * delta / dx

    # Frontera y=0 (Abajo)
    for i in range(nx):
        key = ('y', 0, i)
        if key in bc_funcs and bc_funcs[key][0] == 'Convection':
            p = idx(i, 0, nx)

            hc_vec[p] += hc * delta / dy
            eps_vec[p] += eps * delta / dy

    # Identificar nodos Dirichlet (solo en la frontera superior y=1 para x<=0.5)
    dir_nodes = []
    dir_values = []
    for i in range(nx):
        key = ('y', ny - 1, i)
        if key in bc_funcs and bc_funcs[key][0] == 'Dirichlet':

            dir_nodes.append(idx(i, ny - 1, nx))
            dir_values.append(bc_funcs[key][1])

    # tiempo
    dt = params['dt']
    t_final = params['t_final']
    nt = int(np.ceil(t_final / dt))

    # guardado
    save_every = params.get('save_every', 10)
    times = []
    saved_T = []
    sensor_positions = params['sensors']

    sensor_inds = [closest_index(p, x, y) for p in sensor_positions]
    sensor_history = np.zeros((len(sensor_inds), int(np.ceil(nt / save_every)) + 2)) # +2 for t=0 and final
    sensor_times = []

    profile_times = [0.0, t_final / 2.0, t_final]
    profile_saved = {pt: None for pt in profile_times}


    energy_list = []

    # Iteración temporal
    Tn = T.copy()
    start_time = time.time()
    save_count = 0
    print('Iniciando bucle temporal: nt =', nt)
    
    # Guardar estado inicial t=0
    times.append(0.0)
    saved_T.append(Tn.copy())
    sensor_times.append(0.0)
    for si, pind in enumerate(sensor_inds):

        sensor_history[si, save_count] = Tn.ravel()[pind]
    if 0.0 in profile_times:
        profile_saved[0.0] = Tn[ny // 2, :].copy()

    area_cell = dx * dy
    E = np.sum(rho * Cp * delta * Tn) * area_cell

    energy_list.append(E)
    save_count += 1
    
    for n in range(1, nt + 1):
        t = n * dt
        
        # Convertir temperatura actual a vector
        Tn_vec = Tn.ravel()

        # Método de congelación: evaluar términos no lineales en T^n
        diag_Mdt = Mvec / dt
        
        # Pérdidas por convección y radiación en el instante n
        Q = hc_vec * (Tn_vec - Tinf) + eps_vec * sigma * (Tn_vec ** 4 - Tinf ** 4)
        
        # Construir sistema lineal
        rad_coeff = eps_vec * sigma * (Tn_vec ** 3)  # coeficiente congelado (vector)
        conv_coeff = hc_vec                          # (vector)
        A = np.diag(diag_Mdt) - 0.5 * L_K + 0.5 * np.diag(conv_coeff + rad_coeff)
        
        # Crank-Nicolson: el flujo constante aporta lo mismo en n y n+1.
        RHS = diag_Mdt * Tn_vec + 0.5 * (L_K.dot(Tn_vec) - Q) + K_const
        RHS += 0.5 * (hc_vec * Tinf + eps_vec * sigma * Tinf ** 4)
        
        # Aplicar Dirichlet y resolver
        apply_dirichlet_rows(A, RHS, dir_nodes, dir_values)
        
        # Resolver sistema lineal
        T_new_vec = np.linalg.solve(A, RHS)
        
        # Actualizar temperatura para siguiente paso
        Tn = T_new_vec.reshape((ny, nx)).copy()
        Tn = np.maximum(Tn, 1e-6) # Evitar temperaturas negativas

        # Guardar
        if n % save_every == 0 or n == nt:
            times.append(t)
            saved_T.append(Tn.copy())
            sensor_times.append(t)
            for si, pind in enumerate(sensor_inds):
                sensor_history[si, save_count] = Tn.ravel()[pind]
            save_count += 1

            # perfiles
            if abs(t - (t_final / 2.0)) < (dt/2) and profile_saved[t_final / 2.0] is None:
                profile_saved[t_final / 2.0] = Tn[ny // 2, :].copy()

            if n == nt: # Asegurar que el último se guarde
                profile_saved[t_final] = Tn[ny // 2, :].copy()

            # energía
            area_cell = dx * dy
            E = np.sum(rho * Cp * delta * Tn) * area_cell
            energy_list.append(E)

    elapsed = time.time() - start_time
    print(f'Simulación completada en {elapsed:.1f} s. Guardados {save_count} snapshots.')

    results = {
        'x': x,
        'y': y,
        'times': times,
        'saved_T': saved_T,
        'sensor_history': sensor_history[:, :save_count],
        'sensor_times': sensor_times,
        'sensor_positions': sensor_positions,
        'profile_saved': profile_saved,
        'energy_list': energy_list,
        'kappa': kappa,
        'L_K': L_K,
        'K_const': K_const,
    }
    return results


def plot_sensor_history(results):
    """Grafica la evolución temporal de la temperatura en los sensores."""
    sensor_history = results['sensor_history']
    sensor_times = results['sensor_times']
    sensor_positions = results['sensor_positions']
    
    fig, ax = plt.subplots(figsize=(10, 6))
    
    for i, pos in enumerate(sensor_positions):
        label = f'Sensor ({pos[0]:.2f}, {pos[1]:.2f})'
        ax.plot(sensor_times, sensor_history[i, :], '-o', label=label, markersize=4)
    
    ax.set_xlabel('Tiempo [s]')
    ax.set_ylabel('Temperatura [K]')
    ax.set_title('Evolución temporal de la temperatura en los sensores')
    ax.grid(True)
    ax.legend()
    plt.tight_layout()
    plt.show()

def plot_results(results, params):
    x = results['x']
    y = results['y']
    X, Y = np.meshgrid(x, y)
    T_final = results['saved_T'][-1]

    # Crear una figura con dos subplots
    fig = plt.figure(figsize=(15, 6))
    
    # Subplot 1: Campo de temperatura final
    ax1 = fig.add_subplot(121)
    
    # Encontrar min/max de los resultados finales para una buena escala
    T_min = np.min(T_final)
    T_max = np.max(T_final)
    
    levels = np.linspace(T_min, T_max, 200)
    if np.isclose(T_min, T_max):
        levels = np.linspace(T_min - 0.5, T_max + 0.5, 2)

    
    scalarField = ax1.contourf(X, Y, T_final, cmap="inferno", levels=levels)
    plt.colorbar(scalarField, ax=ax1, label='T [K]')
    ax1.set_title(f"Temperatura en t = {results['times'][-1]:.1f} s")
    ax1.set_xlabel('x [m]')
    ax1.set_ylabel('y [m]')

    # Subplot 2: Historia de los sensores
    ax2 = fig.add_subplot(122)
    sensor_history = results['sensor_history']
    sensor_times = results['sensor_times']
    sensor_positions = results['sensor_positions']
    
    for i, pos in enumerate(sensor_positions):
        label = f'Sensor ({pos[0]:.2f}, {pos[1]:.2f})'
        ax2.plot(sensor_times, sensor_history[i, :], '-', label=label, markersize=4)
    
    ax2.set_xlabel('Tiempo [s]')
    ax2.set_ylabel('Temperatura [K]')
    ax2.set_title('Evolución temporal de la temperatura')
    ax2.grid(True)
    ax2.legend()
    
    plt.tight_layout()
    plt.show()


def main():
    # parámetros (puede ajustarse)
    params = {
        'Lx': 1.0,
        'Ly': 1.0,
        'dx': 0.05,  # Refinando la malla para mejores gráficos
        'dy': 0.05,
        'delta': 0.02,
        # material acero izquierda (k1)
        'rho1': 7850.0,
        'Cp1': 497.0,
        'k1': 15.3,
        # aluminio derecha (k2)
        'rho2': 2710.0,
        'Cp2': 904.0,
        'k2': 222.0,
        'hc': 200.0,
        'eps': 1.0,  # 100 % de emisividad
        'sigma': 5.67e-8,
        'Tinf': 300.0,
        'T0': 300.0,
        'T_top_left': 350,
        # tiempo
        'dt': 0.01,  
        't_final': 1,
        'max_iter': 20,
        'tol': 1e-6,
        'save_every': 10, 
        'qdot': -20000000,  # Un valor NEGATIVO para un flujo ENTRANTE
        'sensors': [(0.25, 0.5), (0.5, 0.5), (0.75, 0.5)],
    }

    results = solve_time_dependent(params)
    plot_results(results, params)
    plot_sensor_history(results)  # Graficar también la historia de los sensores por separado

main()
