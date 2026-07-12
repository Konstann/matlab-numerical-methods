clc;
clear all;

%Tuning parameters 
target = 0.02;        % Sprinkler concentration target
tolerance = 0.0002;    % maximum deviation allowed from the required concentration 
maxIter = 200;         % Maximum number of iterations in case of infinite looping

% Initial guess for input concentrations
CA = 0.01; CB = 0.01; CC = 0.01; CD = 0.01;

% Ode solution before tuning 
[t, ysol_initial] = ode45(@(t,c) Problem3(t,c,CA,CB,CC,CD), [0 10], zeros(9,1));

% Plot the graph before any tuning has taken place 
figure
hold on
grid minor
lineStyles = {'-', '--', ':', '-.'}; 
%Plot each solution 
for i = 1:9
    style = lineStyles{mod(i-1, length(lineStyles)) + 1};
    plot(t, ysol_initial(:,i), style, 'LineWidth', 1.5)
    leg{i} = ['Node ', num2str(i)];
end

xlabel('Time t')
ylabel('Concentration c_i(t)')
legend(leg, 'Location', 'Best')
title('Initial Solution Before Tuning')
hold off

% -Iteration loop for tuning 
for iter = 1:maxIter
    % Solve ODE using initial concentrations of CA, CB, CC, CD
    [t, ysol] = ode45(@(t,c) Problem3(t,c,CA,CB,CC,CD), [0 10], zeros(9,1));
    
    % Get the final concentration at nodes of interest when T=10
    finalC = ysol(end,:);
    sprinklers = finalC(6:9); % Get concentrations at nodes 6-9 where sprinkler are located

    % Show iteration and concentration after each iteration has taken place 
    fprintf('Iteration %d:\n', iter);
    fprintf('Final Node 6-9 concentrations: %.5f %.5f %.5f %.5f\n', sprinklers);
    fprintf('Current CA=%.5f, CB=%.5f, CC=%.5f, CD=%.5f\n\n', CA, CB, CC, CD);
    
    % Check if the target concentration has been met(within deviation
    % target)
    if all(abs(sprinklers - target) <= tolerance)
        disp(['Succesfull after ', num2str(iter), ' iterations!']);
        break;
    end
    
    % Update CA, CB, CC, CD based on the current error using proportional
    % scaling, ensures the target is reached quicker 
    CA = CA * (target / sprinklers(1));
    CB = CB * (target / sprinklers(2));
    CC = CC * (target / sprinklers(3));
    CD = CD * (target / sprinklers(4));
end

% Final solution after tuning has finished using the new inputs for CA-CD
[t, ysol_final] = ode45(@(t,c) Problem3(t,c,CA,CB,CC,CD), [0 10], zeros(9,1));

% Plot final concentration graph after tuning has taken place 
figure
hold on
grid minor
%Graph the solution of each node over time 
%Loopo through line styles so that colours are not repeated 
for i = 1:9
    style = lineStyles{mod(i-1, length(lineStyles)) + 1};
    plot(t, ysol_final(:,i), style, 'LineWidth', 1.5)
    leg{i} = ['Node ', num2str(i)];
end

xlabel('Time t')
ylabel('Concentration c_i(t)')
legend(leg, 'Location', 'Best')
title('Final Solution After Tuning')
hold off

% System of odes to be solved 
%Using q values obtained from problem 1 
%Prepare column vector F to store results
function F = Problem3(t, c, CA, CB, CC, CD)
    Q = [11.0400,10.3685,9.5547,8.3857,1.0612,0.3852,1.0567,0.1867,1.0006,-0.0624,1.1066,-0.1494,62.0987,70.3350];
    S = [0.68,0.87,1.06,1.26];
    F = zeros(9,1); 
    F(1) = CA - Q(5)*c(1) - Q(1)*c(1);
    F(2) = CB + Q(1)*c(1) + Q(6)*c(6) - Q(2)*c(2) - Q(7)*c(2);
    F(3) = Q(2)*c(2) + CC + Q(8)*c(7) - Q(3)*c(3) - Q(9)*c(3);
    F(4) = CD + Q(3)*c(3) - Q(10)*c(4) - Q(11)*c(4) - Q(4)*c(4);
    F(5) = Q(4)*c(4) - Q(12)*c(5) - Q(13)*c(5);
    F(6) = Q(5)*c(1) - Q(6)*c(6) - S(1)*c(6);
    F(7) = Q(7)*c(2) - Q(8)*c(7) - S(2)*c(7);
    F(8) = Q(9)*c(3) + Q(10)*c(4) - S(3)*c(8);
    F(9) = Q(11)*c(4) + Q(12)*c(5) - S(4)*c(9);
end
