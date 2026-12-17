%% Adaptive Kuramoto model (Seliger, Young & Tsimring 2002)
%
% Simulates N coupled phase oscillators with slowly adapting Hebbian
% couplings, then animates phases and couplings.
%
% Requires: kuramoto_rhs.m, simulate_kuramoto.m, animate_kuramoto.m

clear; clc;

%% ---- Model ----
N          = 8;                     % number of oscillators
DeltaOmega = 1;                     % frequency spread

modelStruct        = struct();
modelStruct.N      = N;
modelStruct.omega  = DeltaOmega * rand(N,1);  % uniform in [0, DeltaOmega]
modelStruct.alpha  = 1;                       % adaptation amplitude
modelStruct.eps    = 1;                    % slow adaptation rate
modelStruct.F      = @(d) sin(d);             % Kuramoto coupling
modelStruct.G      = @(d) cos(d);             % Hebbian adaptation
modelStruct.adaptive = true;                  % K evolves

%% ---- Initial state ----
phi0 = 2*pi*rand(N,1);                        % random phases
K0   = 1*rand(N);                          % small random coupling
K0   = (K0+K0')/2;                            % enforce symmetry
K0(1:N+1:end) = 0;                            % zero diagonal
y0   = [phi0; K0(:)];                         % pack state vector

%% ---- Simulate ----
T  = 500;                                    % final time (eps*T ~ 4 slow units)
dt = 2;                                      % output sample time

opts = odeset('RelTol', 1e-6, 'AbsTol', 1e-8, ...
              'MaxStep', 0.05);               % cap step to resolve slow dynamics

tic;
[t, phi, K] = simulate_kuramoto(modelStruct, y0, T, dt, opts);
fprintf('Integration done in %.2fs: %d samples, phi is %dx%d, K is %dx%dx%d\n', ...
        toc, numel(t), size(phi,1), size(phi,2), size(K,1), size(K,2), size(K,3));

%% ---- Animate ----
% Two figures: phase/coupling ring and Kuramoto order parameter.
animate_kuramoto(phi, K, struct('frameRate', 25, 'frameStep', 1, ...
    'saveGif', "Adaptive_Kuramoto_Dynamics eps " + num2str(modelStruct.eps)+".gif", 'gifFig','main'));