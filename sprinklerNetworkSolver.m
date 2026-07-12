function [Q, Headloss] = sprinklerNetworkSolver(Qin, multiplier)

    % Function to solve sprinkler flow rates given inlet flow and multipliers
    %Takes Qin and multiplies as its inputs 
    % Constants
    mu = 0.0013076;
    rho = 998;
    g = 9.81;
    epsilon = 0;

    % Geometry
    Dia = [0.05,0.05,0.05,0.05,0.02,0.02,0.02,0.02,0.02,0.02,0.02,0.02,0.10,0.10]';
    L = [6,4,4,6,4.472135955,2.828427124,2.828427124,2.828427124,...
         2.828427124,2.828427124,2.828427124,4.472135955,20,0]';

    % Initial guess
    q = ones(14,1);
    precision = 0.0001;
    difference = 1;

   
    %  Sprinkler Demands (converted to m^3/s) ---
s1 = (0.676 * multiplier(1)) / 1000;
s2 = (0.87 * multiplier(2)) / 1000;
s3 = (1.063 * multiplier(3)) / 1000;
s4 = (1.256 * multiplier(4)) / 1000;

    % Iterative solver
    while difference > precision 
        

        % Reynolds number for each pipe
        Re = (4 * rho .* q) ./ (mu * pi * Dia);

        % Friction factor estimation with minimal fallback
        
        for i = 1:length(q)
            if Re(i) < 2300
                % Impossible flow: use smooth formula
                Fi(i) = 64 ./Re(i);
            else
                if Re(i) > 0
                % Laminar or transitional
                Fi(i) = colebrook(Re(i), epsilon);
                elseif Re(i)< 0 
                % Fully turbulent: use Colebrook for Re > 4000
                Fi = -Fi;
                end
            end
        end

        % Headloss coefficient (Darcy-Weisbach inspired)
        K = (8 .* Fi' .* L) ./ (pi^2 * g .* Dia.^5);
        D = 2 * K .* q;
        Di = -K .* q.^2;

        % System of equations (14 unknown pipe flows)
        A = [... % Mass conservation + energy equations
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
             s1; s2; s3; s4;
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

    Q = q;  % Output only Q (no headLoss for now)
    Q = Q*1000;
    Headloss = K .* (Q / 1000).^2;  % Headloss in meters (Q back to m³/s for the equation)
end
