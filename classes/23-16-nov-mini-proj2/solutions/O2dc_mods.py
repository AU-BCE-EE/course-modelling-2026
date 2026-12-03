"""
File: O2dc_mods.py
Authors: Frederik R. Dalby and Sasha D. Hafner
Course: Modelling 2026

Description:
    A model for oxygen transport and consumption in a wastewater lagoon.
    Node-based approach. The name dc = diffusion and consumption, and
    O2 is oxygen of course.
"""

import numpy as np 
from scipy.integrate import solve_ivp

def O2dc(
    L, 
    dx, 
    k,
    kl,
    times,
    O2_init, 
    OM_init, 
    O2_sat, 
    D
):

    """
    Dynamic model for dissolved oxygen diffusion and BOD degradation 
    in a stagnant mixture. BOD degradation modeled as a second-order
    reaction. This is a node-based version.

    Parameters
    ----------
    L : float
        Total water column depth (m)
    dx: float
        Distance between nodes (m)
    k : float
        Second-order rate constant for BOD oxidation (m3/kg-s)
    kl : float
        Interphase mass transfer coefficient for oxygen in
        liquid phase units (m/s)
    tmax : float
        Duration of simulation (s)
    nt : int
        Number of evenly spaced times to include in output
    O2_init : float
        Initial uniform O2 concentration (kg/m3)
    OM_init : float
        Initial uniform BOD concentration (kg/m3)
    O2_sat : float
        Saturation O2 concentration (kg/m3)
    D : float 
        Effective (eddy) diffusivity of O2 and BOD (m2/s)

    Returns
    -------
    dictionary
        With elements 't' for time (s), 'dx' for cell center spacing, 'x' 
        for cell positions, 'O2' for O2 concentration (kg/m3), 'OM'
        for BOD concentration, and 'O2in' for cumulative mass 
        transfer of O2 through the upper surface (kg/m2).
    """
  
    def rates(
        t, 
        y, 
        dx, 
        x_grid, 
        O2_sat, 
        k,
        kl,
        D
    ):
        
        """
        Internal function for calculating state variable derivatives.

        Parameters
        ----------
        t : float
            Time for evaluation of derivatives (s)
        y : array
            State variable values, O2 and OM concentrations for all nodes (kg/m3) 
        dx : float
            Node spacing (m)
        x_grid : array
            Grid of node positions (m) (used only for length)
        O2_sat : float
            O2_sat from main function
        k : float
            k from main function
        kl: float
            kl from main function
        D : float
            D from main function


        Returns
        -------
        array
            With derivatives for each state variable
        """

        # Initialize arrays for derivatives
        N = len(x_grid)
        dO2dt = np.zeros(N)
        dOMdt = np.zeros(N)
        
        # Extract state variable arrays (both kg/m3 as O2)
        O2 = y[:N]
        OM = y[N:2*N]
        
        # For O2, BC is Robin at top
        # J = -D * dO2/dx = kl * (O2_sat - O2[0]). Now descretize dO2/dx
        # -D * (O2[1] - O2_ghost)/(2*dx)
        O2_ghost = 2*dx*kl/D * (O2_sat - O2[0]) + O2[1]
        dO2dt[0] = D * ((O2[1] - 2 * O2[0] + O2_ghost) / dx**2)
        # For OM, BC is Neumann at top with zero flux. Substitute ghost point. 
        dOMdt[0] = D * ((OM[1] - 2 * OM[0] + OM[1]) / dx**2)

        # BC is Neumann at bottom with zero flux for both. Substitute the O2[N+1] ghost point.  
        dO2dt[-1] = D * ((O2[-2] - 2 * O2[-1] + O2[-2]) / dx**2)
        dOMdt[-1]  = D  * (( OM[-2] - 2 * OM[-1]  +  OM[-2]) / dx**2) 
        
        # Inner nodes, use loop with central difference method
        for i in range(1, N - 1):
            dO2dt[i] = D * ((O2[i-1] - 2 * O2[i] + O2[i+1]) / dx**2)
            dOMdt[i]  = D  * ((OM[i-1]  - 2 *  OM[i]  + OM[i+1]) / dx**2) 

        # Add oxidation of substrate
        # Can be done like this because calculation (but not the value) is exactly the same for every node
        # Remember that O2 and OM are arrays, not scalars
        respir = k * O2 * OM
        dO2dt = dO2dt - respir
        dOMdt = dOMdt - respir
        # Could use -= above, e.g., dO2dt -= respir
        
        # Flux of O2 through first node O2[0]
        J_in_O2 = -D * (O2[1] - O2_sat) / (2*dx)
        
        # Combine derivatives for O2 and substrate together in one array
        dydt = np.concatenate((dO2dt, dOMdt))

        # And append the O2 surface flux on the end
        dydt = np.append(dydt, J_in_O2)

        # And return them all
        return dydt

    # Now to solve the model we need to sort out some inputs
    # The x grid (m)
    # Note that with this approach dx needs to be a factor of L
    # Could instead set number of nodes as parameter and calculate dx
    x_grid = np.arange(0, L + dx, dx)

    # Initial state variable values (both kg/m3 as O2)
    # Alterative is np.full(len(x_grid), O2_init) but it would create an integer array is O2_init is integer, avoid with this: np.full(len(x_grid), O2_init, dtype=float)
    O20 = np.zeros(len(x_grid))
    O20[:] = O2_init
    OM0 = np.zeros(len(x_grid))
    OM0[:] = OM_init
    
    # Combine state variables (still kg/m3 as O2)
    y0 = np.concatenate((O20, OM0))
    # Add state var for cumulative O2 transport at the surface (kg/m2)
    y0 = np.append(y0, 0.)

    # Have solve_ivp() solve the problem
    sol = solve_ivp(
        rates, 
        t_span = [np.min(times), np.max(times)], 
        y0 = y0, 
        method = "LSODA",
        t_eval = times, 
        args = (dx, x_grid, O2_sat, k, kl, D)
    )

    # Unpack output from solve_ivp()
    O2 = sol.y[:len(x_grid),:]
    OM = sol.y[len(x_grid):(2*len(x_grid)),:]
    O2_in = sol.y[-1,:]
    t = sol.t

    # And finally return all results in a dictionary
    return {
        "O2": O2,
        "OM": OM,
        "O2_in" : O2_in,
        "t" : t,
        "x" : x_grid,
        "dx": dx
    }

def O2dc1e(
    L, 
    dx, 
    k,
    kl,
    times,
    O2_init, 
    OM_init, 
    O2_sat, 
    D
):

    """
    Dynamic model for dissolved oxygen diffusion and BOD degradation 
    in a stagnant mixture. BOD degradation modeled as a second-order
    reaction. This is also a node-based version like O2dc but uses
    one line of code for derivative calculations for entire state
    variable arrays, including both boundaries and avoiding a loop.

    Parameters
    ----------
    L : float
        Total water column depth (m)
    dx: float
        Distance between nodes (m)
    k : float
        Second-order rate constant for BOD oxidation (m3/kg-s)
    kl : float
        Interphase mass transfer coefficient for oxygen in
        liquid phase units (m/s)
    tmax : float
        Duration of simulation (s)
    nt : int
        Number of evenly spaced times to include in output
    O2_init : float
        Initial uniform O2 concentration (kg/m3)
    OM_init : float
        Initial uniform BOD concentration (kg/m3)
    O2_sat : float
        Saturation O2 concentration (kg/m3)
    D : float 
        Effective (eddy) diffusivity of O2 and BOD (m2/s)

    Returns
    -------
    dictionary
        With elements 't' for time (s), 'dx' for cell center spacing, 'x' 
        for cell positions, 'O2' for O2 concentration (kg/m3), 'OM'
        for BOD concentration, and 'O2in' for cumulative mass 
        transfer of O2 through the upper surface (kg/m2).
    """
  
    def rates(
        t, 
        y, 
        dx, 
        x_grid, 
        O2_sat, 
        k,
        kl,
        D
    ):
        
        """
        Internal function for calculating state variable derivatives.

        Parameters
        ----------
        t : float
            Time for evaluation of derivatives (s)
        y : array
            State variable values, O2 and OM concentrations for all nodes (kg/m3) 
        dx : float
            Node spacing (m)
        x_grid : array
            Grid of node positions (m) (used only for length)
        O2_sat : float
            O2_sat from main function
        k : float
            k from main function
        kl: float
            kl from main function
        D : float
            D from main function


        Returns
        -------
        array
            With derivatives for each state variable
        """

        # Get number of nodes
        N = len(x_grid)
        
        # Extract state variable arrays (both kg/m3 as O2)
        O2 = y[:N]
        OM = y[N:2*N]
        
        # For O2, BC is Robin at top
        # J = -D * dO2/dx = kl * (O2_sat - O2[0]). Now descretize dO2/dx
        # -D * (O2[1] - O2_ghost)/(2*dx)
        O2_ghost = 2*dx*kl/D * (O2_sat - O2[0]) + O2[1]
        O2 = np.insert(O2, 0, O2_ghost)

        # Everything else is Neumann
        O2 = np.append(O2, O2[1])
        OM = np.insert(OM, 0, OM[1])
        OM = np.append(OM, OM[1])

        # Now get derivatives everywhere in one line each (kg/m3-s as O2)
        # And include substrate oxidation (kg/m3-s) as well
        dO2dt = D * ((O2[2:] - 2 * O2[1:-1] + O2[:-2]) / dx**2) - k * O2[1:-1] * OM[1:-1]
        dOMdt = D * ((OM[2:] - 2 * OM[1:-1] + OM[:-2]) / dx**2) - k * O2[1:-1] * OM[1:-1]

        # Flux of O2 through first node O2[0]
        J_in_O2 = -D * (O2[1] - O2_sat) / (2*dx)
        
        # Combine derivatives for O2 and substrate together in one array
        dydt = np.concatenate((dO2dt, dOMdt))

        # And append the O2 surface flux on the end
        dydt = np.append(dydt, J_in_O2)

        # And return them all
        return dydt

    # Now to solve the model we need to sort out some inputs
    # The x grid (m)
    # Note that with this approach dx needs to be a factor of L
    # Could instead set number of nodes as parameter and calculate dx
    x_grid = np.arange(0, L + dx, dx)

    # Initial state variable values (both kg/m3 as O2)
    # Alterative is np.full(len(x_grid), O2_init) but it would create an integer array is O2_init is integer, avoid with this: np.full(len(x_grid), O2_init, dtype=float)
    O20 = np.zeros(len(x_grid))
    O20[:] = O2_init
    OM0 = np.zeros(len(x_grid))
    OM0[:] = OM_init
    
    # Combine state variables (still kg/m3 as O2)
    y0 = np.concatenate((O20, OM0))
    # Add state var for cumulative O2 transport at the surface (kg/m2)
    y0 = np.append(y0, 0.)

    # Have solve_ivp() solve the problem
    sol = solve_ivp(
        rates, 
        t_span = [np.min(times), np.max(times)], 
        y0 = y0, 
        method = "LSODA",
        t_eval = times, 
        args = (dx, x_grid, O2_sat, k, kl, D)
    )

    # Unpack output from solve_ivp()
    O2 = sol.y[:len(x_grid),:]
    OM = sol.y[len(x_grid):(2*len(x_grid)),:]
    O2_in = sol.y[-1,:]
    t = sol.t

    # And finally return all results in a dictionary
    return {
        "O2": O2,
        "OM": OM,
        "O2_in" : O2_in,
        "t" : t,
        "x" : x_grid,
        "dx": dx
    }
