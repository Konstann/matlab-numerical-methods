%% H7137 Portfolio Problem 3 - Year 24/25 
% Author: Dr Mark Puttock-Brown
% Organisation: University of Sussex 
% Version: 1.0
% Copyright: © 2025, University of Sussex% 
% Licensed under the Creative Commons Attribution 4.0 International (CC BY 4.0) License.
% You are free to share, adapt, and use this work, even commercially, under the terms of this license.
% For details, visit: https://url.uk.m.mimecastprotect.com/s/sltwCJQ7JCqlMglGFVfKfyosLZ?domain=creativecommons.org/

% Description: Solution to the axisymmetric conduction equation (cylindrical
% coordinates) for a pipe section in the r-z plane. 

%% Clear workspace
clear all
close all
clc

%%  Numerical Solution Setup 

Bnodes = 8;             % Base number of nodes in r & z 
Znodes = Bnodes*4*2+1;  % # of Nodes in z-direction
Rnodes = Bnodes+1;      % # of nodes in r-direction 
time = 100;             % Solution time in [s]

L  = 0.0064*4*2;        % Axial Length (z) [m]
th = 0.0064;            % Pipe wall (r) [m]

dz = L  / (Znodes-1);   % Distance between nodes in z
dr = th / (Rnodes-1);   % Distance between nodes in r 

for i = 1:Znodes        % Array position of nodes in z
    Z(i) = (i-1)*L/(Znodes-1);
end

for j = 1:Rnodes        % Array position of nodes in r
    R(j) = (j-1)*th/(Rnodes-1);
end

dt = 0.001;         % Time step [s]
Tsteps = time/dt;   % ~ of time steps 

%% Physical Properties Setup 

% Aluminium Pipe Properties
rho = 2700;         % Density [kg/m^3]
c = 900;            % Specific Heat [ J/kg K]
k = 237;            % Thermal Conductivity [W/mK]
alpha = k/(rho*c);  % Thermal Diffusivity of Pipe

% Flow Properties
Water.rho = 998;    % Density [kg/m^3]
Water.mu = 0.01;    % Viscosity [Pa s]
Water.k  = 0.6;     % Thermal Conductivity [W/mK]
Water.Pr = 0.71;    % Prandtl Number 
Water.T = 283;      % Water Temperature [K]

% Pipe Properties
Pipe.Di = 4*25.4/1000;          % Pipe Inner Diameter [m]
Pipe.th = 25.4/4/1000;          % Pipe wall thickness [m]
Pipe.Do = Pipe.Di + Pipe.th;    % Pipe Outer Diameter [m]
Pipe.Ac = (pi/4)*(Pipe.Di^2);   % Pipe Cross-sectional Area [m]
Pipe.Qr = 65/1000;              % Pipe Volumetric Flow Rate [m^3/s] UPDATE TO YOUR PIPE 13 VALUE
Pipe.Md = Pipe.Qr*Water.rho;    % Pipe Mass Flow Rate [kg/s]
Pipe.U  = Pipe.Qr/Pipe.Ac;      % Pipe Flow Velocity 
Pipe.ReD = Water.rho*Pipe.U*Pipe.Di/Water.mu;   % Pipe Reynolds Number  
Pipe.Nu = 0.023*(Pipe.ReD^0.8)*(Water.Pr^0.4);  % Pipe Nusselt Number (Using Bittus-Boelter Equation
Pipe.h  = (Pipe.Nu*Water.k/Pipe.Di);            % Pipe Heat Transfer Coefficient
Pipe.T  = 10;                                   % Pipe Flow 

% Boundary Conditions
q_solar = 1000;         % Peak Solar Radiation on Pipe Outer Surface
q_wall = 0;             % Adiabatic Wall Boundaries on Pipe Sides
h = Pipe.h;             % Heat Transfer Coefficient on Pipe Inner Surface 
Tf = Water.T;           % Flow Temperature for Inner Surface 
Tini = 273 + 50;        % Intial Temperature of Pipe. 

FoZ = (alpha*dt)/(dz^2); % Fourier Number, keep below 0.25
FoR = (alpha*dt)/(dr^2); % Fourier Number, keep below 0.25
% Note: Fourier Number can be different for r and z, however the setup of
% the code above means they are equal. This makes the Finite Difference
% code simplier. If you update the node number, ensure that FoR and FoZ are
% equal or you need to derive the equations for different Fo numbers in r &
% z

Fo = FoR; % Fourier Number 

Radius = zeros(Rnodes,Znodes);  % Pre-allocate an array for the Radius of each node
for i = 1:length(R)             % Define Radius for each node in pipe
    Radius(i,:) = R(i) + Pipe.Di;
end

Radius = flip(Radius);        
%initialize temperature measurement locations 
T_old = Tini.*ones(Rnodes,Znodes);
T_mid = zeros(1, Tsteps);
T_inner_surface_over_time = zeros(1, Tsteps);
T_outer_surface_over_time = zeros(1, Tsteps);

mid_r = ceil(Rnodes/2);
mid_z = ceil(Znodes/2);
%initialize temperature difference values to be
%used for Robins type boundary nodes
delta_t = zeros(1, Tsteps);
%Initialize iteration variable(used for debugging purposes)
iteration = 0;

%Main for loop 
for t = 1:Tsteps
    %Increase iteration value for each time loop is ran 
    iteration = iteration +1; 
   % to be used instead of Q for nodes on the inner radius of the pipe 
    if t == 1
        %delta_T is used to calculate heat flux , an initial delta_T value
        %is required to be used in heat_flux, so in the first time step I
        %calculate delta T as Initial tempereature - Fluid temperature
        delta_T = (273+50)-283;  % Initial guess
    else
       %all subsequent iterations use the last calculated delta_T value
        delta_T = delta_t(t - 1);
    end
   %heat_flux replaced q in robins boundary nodes , as these are heat
   %transfer nodes 
    heat_flux = h * pi * Pipe.Di * delta_T;
    
    % Interior Nodes loop and equation
    for i = 2:(Rnodes - 1)
    for j = 2:(Znodes - 1)
        T(i,j) = T_old(i,j)*(1 - 4*Fo) + ...
                 T_old(i+1,j)*(((alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
                 T_old(i-1,j)*(((-alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
                 T_old(i,j+1)*Fo + ...
                 T_old(i,j-1)*Fo;
    end
end


    % Top Edge Nodes loop and equation
    i = 1;
    for j = 2:Znodes-1
        T(i,j) = T_old(i,j)*(1 - 4*Fo) + ...
             T_old(i+1,j)*(((alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
             (T_old(i+1,j) + ((2*dz*q_solar)/k))*(((-alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
             T_old(i,j+1)*Fo + ...
             T_old(i,j-1)*Fo;
    end

    % Top Left Corner Node loop and equation
    i = 1; j = 1;
    T(i,j) = T_old(i,j)*(1 - 4*Fo) +...
        T_old(i+1,j)*(((alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
         (T_old(i+1,j) + ((2*dz*q_solar)/k))*(((-alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
         T_old(i,j+1)*Fo + ...
         (T_old(i,j+1) - (2*dz*q_wall)/k)*Fo;

    % Top Right Corner Node loop and equation
    i = 1; j = Znodes;
    T(i,j) = T_old(i,j)*(1 - 4*Fo) +...
        T_old(i+1,j)*(((alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
         (T_old(i+1,j) + ((2*dz*q_solar)/k))*(((-alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
         T_old(i,j-1)*Fo + ...
         (T_old(i,j-1) - (2*dz*q_wall)/k)*Fo;

    % Left Edge Nodes loop and equation
    for i = 2:Rnodes-1
        j = 1;
       T(i,j) = T_old(i,j)*(1 - 4*Fo) + ...
             T_old(i+1,j)*(((alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
             T_old(i-1,j)*(((-alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
             T_old(i,j+1)*Fo + ...
             (T_old(i,j+1) - (2*dz*q_wall)/k)*Fo;
    end

    % Bottom Left Corner Node loop and equation
    i = Rnodes; j = 1;
    T(i,j) = T_old(i,j)*(1 - 4*Fo) +...
        T_old(i-1,j)*(((alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
         (T_old(i-1,j) - ((2*dr*h)/k)*(T_old(i,j) - Tf))*(((-alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
         T_old(i,j+1)*Fo + ...
         (T_old(i,j+1) - (2*dz*q_wall)/k)*Fo;


    % Bottom Edge Nodes loop and equation
    i = Rnodes;
    for j = 2:Znodes-1
         T(i,j) = T_old(i,j)*(1 - 4*Fo) + ...
             T_old(i-1,j)*(((alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
             (T_old(i-1,j) - ((2*dr*h)/k)*(T_old(i,j) - Tf))*(((-alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
             T_old(i,j+1)*Fo + ...
             T_old(i,j-1)*Fo;
    end

    % Right Edge Nodes loop and equation
    for i = 2:Rnodes-1
        j = Znodes;
         T(i,j) = T_old(i,j)*(1 - 4*Fo) + ...
             T_old(i+1,j)*(((alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
             T_old(i-1,j)*(((-alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
             T_old(i,j-1)*Fo + ...
             (T_old(i,j-1) - (2*dz*q_wall)/k)*Fo;
    end

    % Bottom Right Corner Node loop and equation
    i = Rnodes; j = Znodes;
    T(i,j) = T_old(i,j)*(1-4*Fo)+...
        T_old(i-1,j)*(((alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
         (T_old(i-1,j) - ((2*dr*h)/k)*(T_old(i,j) - Tf))*(((-alpha*dt)/(Radius(i,j)*2*dr)) + Fo) + ...
         T_old(i,j-1)*Fo + ...
         (T_old(i,j-1) - (2*dz*q_wall)/k)*Fo;

    
    

    % Save inner and outer surface temps Nodes loop 
    T_outer_surface_over_time(t) = mean(T(1,end ));
    T_inner_surface_over_time(t) = mean(T(end,: ));
   
    delta_t(t) =  T_outer_surface_over_time(t)-(T_inner_surface_over_time(t)); 
    %At end of loop make the old T the current T before the loop runs again
    
    T_old = T;
    flux = h * pi * Pipe.Di .* delta_t(t);
end

%Hoop stress calculation
% Constants
alpha = 0.000023       % Thermal expansion coefficient [1/K]
nu = 0.31;             % Poisson's ratio
E = 70e9;              % Young's modulus [Pa]
ri = 0.0508;           % Inner radius [m]
ro = 0.054;           % Outer radius [m]
delta_temp = T_outer_surface_over_time -T_inner_surface_over_time;
r_mid = ri+(ro-ri)/2;
% Calculate constant terms
%Save complex terms used for hoopstress
ln_ro_ri = log(r_mid/ri);

term2 = (1- (2* ri^2/ (r_mid^2 - ri^2)) * log(r_mid/ri));
% Hoop stress calculation  
sigma_theta = (delta_temp .* alpha * E )./(2*((1-nu)*ln_ro_ri))  * term2;  % in Pascals
%((2 * (1 - nu) * ln_ro_ri))
%Plotting the hoop stress
figure;
plot(1:Tsteps, sigma_theta, 'r-', 'LineWidth', 1.5);
xlabel('Iteration');
ylabel('Hoop Stress \sigma_\theta (Pa)');
title('Hoop Stress Over Time  \DeltaT');
grid on;


%Plotting inner and outer edge temperatures over time 
figure;
plot(1:Tsteps, T_inner_surface_over_time, 'r-', 'LineWidth', 1.5); hold on;
plot(1:Tsteps, T_outer_surface_over_time, 'b--', 'LineWidth', 1.5);
xlabel('Iteration');
ylabel(' Surface Temperature (K)');
title('Inner and Outer Surface Temperatures Over Time');
legend('Inner Surface', 'Outer Surface');
grid on;


%Plotting a contour plot of the matrix T, use Flipud function to mirror it 
%So that the plot is in the correct orientation 
figure;
contourf(flipud(T), 30, 'LineColor', 'none');  % 30 contour levels, no lines
colormap('turbo');                     
colorbar;
%Makes sure that the y values increase from bottom to top 
set(gca, 'YDir', 'normal');            
xlabel('Column Index');
ylabel('Row Index');
title('Matrix T (Contour Plot with Correct Orientation)');
