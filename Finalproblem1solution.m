clc; clear;


%Constants

mu = 0.0013076;       % Pa·s, dynamic viscosity of water
rho = 998;            % kg/m³, density of water
g = 9.81;             % m/s², gravitational acceleration
epsilon = 0;          % Pipe roughness, not used in this simplified model

% Convert 65 PSIG to meters of head (pressure head at system inlet)
inlet_pressure_psig = 65;
inlet_pressure_m = (inlet_pressure_psig * 6894.76) / (rho * g);  % meters of water column


%  Pipe Diameters and Lengths

Dia = [0.05, 0.05, 0.05, 0.05, 0.02, 0.02, 0.02, 0.02, ...
       0.02, 0.02, 0.02, 0.02, 0.10, 0.10]';  % meters

L = [6, 4, 4, 6, 4.47, 2.83, 2.83, 2.83, ...
     2.83, 2.83, 2.83, 4.47, 20, 0]';  % meters


Qin = 74.2 / 1000;  % Initial flow into system (m³/s)
%Loop for the 5 sections of the system , Final Pipe is Qin into next
%section 
for section = 1:5
    fprintf('\n================= SECTION %d =================\n', section);

    % Sprinkler multipliers based on areas covered as ratios
    multiplier = [1, 1, 1, 1];  % Adjust for each section if needed
    s1 = [0.676,1.643,2.61,3.576,4.543] ./ 1000;
    s2 = [0.87,1.836,2.803,3.97,4.736] ./ 1000;
    s3 = [1.063,2.03,2.996,3.963,4.93] ./ 1000;
    s4 = [1.256,2.223,3.19,4.156,5.123 ] ./ 1000;

    % Initial guess for pipe flows
    q = ones(14, 1);  % m³/s
    precision = 1e-6;
    difference = 1;
    iter = 0;
    max_iter = 100;

    % Solve pipe flows iteratively
    while difference > precision && iter < max_iter
        iter = iter + 1;

        % Reynolds number for each pipe
        Re = (4 * rho .* q) ./ (mu * pi * Dia);

        % Friction factor estimation with minimal fallback
        
        for i = 1:length(q)
            if Re(i) < 2300
                % Use laminar Reynold number
                Fi(i) = 64 ./Re(i);
            else
                %If higher than 2300 and positive
                if Re(i) > 0
                % Turbulent, use colebrook
                Fi(i) = colebrook(Re(i), epsilon);
                elseif Re(i)< 0 
                % Invert the friction factor
                Fi = -Fi;
                end
            end
        end

        % Headloss coefficient (Darcy-Weisbach )
        K = (8 .* Fi' .* L) ./ (pi^2 * g .* Dia.^5);
        D = 2 * K .* q;
        Di = -K .* q.^2;

        % System of equations
        A = [... 
            1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0;
            1, -1, 0, 0, 0, 1, -1, 0, 0, 0, 0, 0, 0, 0;
            0, 1, -1, 0, 0, 0, 0, 1, -1, 0, 0, 0, 0, 0;
            0, 0, 1, -1, 0, 0, 0, 0, 0, 1, -1, 0, 0, 0;
            0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, -1;
            0, 0, 0, 0, 1, -1, 0, 0, 0, 0, 0, 0, 0, 0;
            0, 0, 0, 0, 0, 0, 1, -1, 0, 0, 0, 0, 0, 0;
            0, 0, 0, 0, 0, 0, 0, 0, 1, -1, 0, 0, 0, 0;
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, -1, 0, 0;
            D(1), 0, 0, 0, -D(5), -D(6), 0, 0, 0, 0, 0, 0, 0, 0;
            0, D(2), 0, 0, 0, 0, -D(7), -D(8), 0, 0, 0, 0, 0, 0;
            0, 0, D(3), 0, 0, 0, 0, 0, -D(9), -D(10), 0, 0, 0, 0;
            0, 0, 0, D(4), 0, 0, 0, 0, 0, 0, -D(11), -D(12), 0, 0;
            -D(1), -D(2), -D(3), -D(4), 0, 0, 0, 0, 0, 0, 0, 0, D(13), 0
        ];

        B = [Qin;
             0; 0; 0; 0;
             s1(section); s2(section); s3(section); s4(section);
             -Di(1) + Di(5) + Di(6);
             Di(8) + Di(7) - Di(2);
             Di(9) - Di(3) + Di(10);
             -Di(4) + Di(11) + Di(12);
             Di(1) + Di(2) + Di(3) + Di(4) - Di(13)];

        % Solve for new flow values
        Q_new = gaussPiv(A, B);
        difference = max(abs(Q_new - q));
        q = Q_new;
    end

    % Convert flow rates and compute headloss
    Q = q * 1000;                     % L/s
    Headloss = K .* (Q / 1000).^2;    % m
    Qin = Q(14) / 1000;               % Qin for next section becomes outflow 
                                      %from previous section

    fprintf('Section %d pipe flow rates (L/s):\n', section);
    disp(Q);
    fprintf('Section %d pipe headlosses (m):\n', section);
    disp(Headloss);

   
    % Sprinkler Flow and K-Factor Calculations
    %Nodal pairs , first number is pipe going into sprinkler
    %second number is pipe coming out of the sprinkler 
    sprinkler_pairs = [5 6; 7 8; 9 10; 11 12];
    
    fprintf(' Section %d sprinkler K-factors \n', section);
    for i = 1:4
        p1 = sprinkler_pairs(i, 1);
        p2 = sprinkler_pairs(i, 2);

        Q_sprinkler_lps = Q(p1) - Q(p2);  % Flow exiting to sprinkler p1 is pipe flowing in to sprinkleer 
                                          %p2 is pipe flowing out of
                                          %sprinkler
                                          
                                          
        Q_gpm = Q_sprinkler_lps * 15.8503;
        %Add up all headlosses to find headloss across whole section at
        %each point 
        cumulative_headloss = cumsum(Headloss);
        %Find the remaining pressure head in meters at each sprinkler
        h_sprinkler = inlet_pressure_m - cumulative_headloss(p2);
       %Calculate the pressure of sprinkler using the pressure head at the
       %sprinkler
        pressure_pa = rho * g * h_sprinkler;
        %Convert to Psi/g 
        pressure_psig = pressure_pa / 6894.76;
        %Find k factor using the pressure equation 
        %If pressure is negative use the absolute value pressure value
        if pressure_psig > 0
            Kfactor = Q_gpm / sqrt(pressure_psig);
        else
            Kfactor = Q_gpm / sqrt(abs((pressure_psig)));
        end
        %Display the K-factor of sprinkler
        fprintf('Sprinkler %d (Between Pipe %d & %d): Flow = %.2f L/s, K = %.2f GPM/√psi\n', ...
            i, p1, p2, Q_sprinkler_lps, Kfactor);
    end
end