clc; 
clear; 
close all;

%% STEP 1: Define Physical Parameters
M = 50000;       % Total number of random molecules simulated
D = 80;          % Diffusion coefficient
dt = 0.01;       % Small time step for tracking motion
T = 5;           % Maximum simulation time
N = round(T/dt); % Number of time steps to take
a = 1;           % Radius of the circular receiver

% Transmitter starting coordinates (Point Source)
x0 = 20;          
y0 = 0;          

%% STEP 2: Simulate Molecule Journeys (Monte Carlo Tracking)
arrival_times = [];   % Dynamic array to save exact hit times
arrival_angles = [];  % Dynamic array to save exact hit angles

for m = 1:M
    % Reset molecule back to the transmitter starting position
    x = x0;
    y = y0;

    for step = 1:N
        % Move molecule via standard 2D Brownian Motion
        x = x + sqrt(2*D*dt) * randn;
        y = y + sqrt(2*D*dt) * randn;

        % Calculate distance from the center of the receiver
        distance= sqrt(x^2 + y^2);

        % Check if the molecule hits the absorbing boundary
        if distance<= a
            % Record the exact time and angle of contact
            arrival_times = [arrival_times, step * dt];
            arrival_angles = [arrival_angles, atan2(y, x)];

            % Stop tracking this molecule (Fully Absorbed Condition)
            break; 
        end
    end
end

%% STEP 3: Plot and Validate the Results
% 1. Convert simulated angles from radians to degrees for plotting
simulated_angles_deg = arrival_angles * (180 / pi);

% 2. Calculate the theoretical solution (The Poisson Kernel formula)
theta_theory = linspace(-180, 180, 360);
theta_rad = theta_theory * (pi / 180);
d = sqrt(x0^2 + y0^2); % Source distance

% Mathematical equation for steady-state arrival angle distribution
pdf_theory = (1 / (2 * pi)) * (d^2 - a^2) ./ (d^2 + a^2 - 2*a*d*cos(theta_rad));
pdf_theory_deg = pdf_theory * (pi / 180); % Scale to degrees

% Create the Validation Plot
figure('Color', 'W');
% Plot the simulation data as a histogram
histogram(simulated_angles_deg, 60, 'Normalization', 'pdf');
hold on;
% Overlay the exact analytical solution as a line
plot(theta_theory, pdf_theory_deg, 'r-', 'LineWidth', 3);

% Formatting the graph
grid on;
xlabel('Arrival Angle (Degrees)');
ylabel('Probability Density');
title('Validation: Simulation vs. Analytical Solution');
legend('Monte Carlo Simulation Data', 'Analytical Formula Curve');




%%  EXACT 2-D ANALYTICAL CALCULATION (Bessel Integration)
t_theory = linspace(dt, T, 100);
pdf_2d_exact = zeros(size(t_theory));


% Numerically compute the infinite integral over lambda for each time step
for i = 1:length(t_theory)
    t = t_theory(i);

    % Define the integrand based on the Bessel flux equation
    integrand = @(k)k.*  ...
        (besselj(0, k.*d).*bessely(0, k.*a) - bessely(0, k.*d).*besselj(0, k.*a)) ./ ...
        (besselj(0, k.*a).^2 + bessely(0,k.*a).^2) .* exp(-D .* (k.^2) .* t);

    % Integrate numerically from lambda = 0 to a sufficiently high value (e.g., 50)
    pdf_2d_exact(i) = -(2 * D / (pi * a)) * integral(integrand, 0, 50, 'AbsTol', 1e-6);
end


% Normalize the analytical curve so its area equals 1, matching the histogram
pdf_2d_exact = pdf_2d_exact / trapz(t_theory, pdf_2d_exact);


%%  GRAPHICAL PLOT
figure('Color', 'K');
histogram(arrival_times, 50, 'Normalization', 'pdf');
hold on;
plot(t_theory, pdf_2d_exact, 'r-', 'LineWidth', 3);

grid on;
xlabel('Absorption Time (Seconds)');
ylabel('Probability Density');
title('EXACT 2-D Verification: First-Passage Time Distribution');
legend('Monte Carlo Simulation Data', 'Exact 2-D Analytical Bessel Formula');