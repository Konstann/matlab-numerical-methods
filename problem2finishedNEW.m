% Load data
load('Sprinkler_modifier.mat');     % [1000 x 4] matrix
angles = linspace(0, 360, 1000)';   % Angle in degrees
Qin = 100 / 1000; 
% Flow input (m³/s)
data1 = Sprinkler_modifier(:,1);
data2 = Sprinkler_modifier(:,2);
data3 = Sprinkler_modifier(:,3);
data4 = Sprinkler_modifier(:,4);
% Fit Fourier series to each sprinkler column 
fitA = fit(angles, Sprinkler_modifier(:,1), 'fourier3');
fitB = fit(angles, Sprinkler_modifier(:,2), 'fourier3');
fitC = fit(angles, Sprinkler_modifier(:,3), 'fourier3');
fitD = fit(angles, Sprinkler_modifier(:,4), 'fourier3');


% Allocate matrices to store flowrate and headloss 
Q_fit = zeros(14, 1000);
Headloss_fit = zeros(14, 1000);

% Loop: Use only Fourier-fitted multipliers
for i = 1:1000
    theta = angles(i);
    multiplier = [fitA(theta), fitB(theta), fitC(theta), fitD(theta)];
    
    [Q, Headloss] = sprinklerNetworkSolver(Qin, multiplier);
    Q_fit(:, i) = Q;
    Headloss_fit(:, i) = Headloss;
end

% Plot Flow Rates in 3 subplots
figure;

% Create first  subplot for the Bus Lines (Pipes 13 and 14)
subplot(3, 1, 1);
hold on; %Keeps all the plots same axis 
for pipe = 13:14
    plot(angles, Q_fit(pipe, :), 'DisplayName', ['Pipe ' num2str(pipe)]);%Plot vs angle
end
title('Bus Lines (Pipes 13 & 14)');%Set title
ylabel('Flow Rate (L/s)');%Set y axis label
legend;%Show legend 
grid on;%Add the grid
hold off;%This sub plot is finished so no more plots on to it 

% Create second subplot for Main Lines (Pipes 1 to 4)
subplot(3, 1, 2);
hold on;%Keep all  the plots on the same axis 
for pipe = 1:4
    plot(angles, Q_fit(pipe, :), 'DisplayName', ['Pipe ' num2str(pipe)]);%Plot vs angle
end
title('Main Lines (Pipes 1–4)');
ylabel('Flow Rate (L/s)');
legend;%Show legend 
grid on;%Add the grid
hold off;%This sub plot is finished so no more plots on to it 

% Sprinkler Lines (Pipes 5 to 12)
subplot(3, 1, 3);
hold on;
for pipe = 5:12
    plot(angles, Q_fit(pipe, :), 'DisplayName', ['Pipe ' num2str(pipe)]);%Plot vs angle
end
title('Sprinkler Lines (Pipes 5–12)');
xlabel('Angle (Degrees)');
ylabel('Flow Rate (L/s)');
legend;%Show legend 
grid on;%Add the grid
hold off;%This sub plot is finished so no more plots on to it 


% Plot Headloss 
figure;
hold on;
for pipe = 1:14
    plot(angles, Headloss_fit(pipe, :), 'DisplayName', ['Pipe ' num2str(pipe)]);
end
hold off;
xlabel('Angle (Degrees)');
ylabel('Headloss (m)');
title('Headloss vs. Angle (Using Fourier-Fitted Multipliers)');
legend show;
grid on;