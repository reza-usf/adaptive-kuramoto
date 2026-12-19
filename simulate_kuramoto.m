
function [t_out, phi, K] = simulate_kuramoto(modelStruct, y0, T, dt)
%SIMULATE_KURAMOTO Integrate stochastic Kuramoto model
% using the Euler-Maruyama method.
%
% INPUTS
%   modelStruct : parameter struct for kuramoto_rhs (contains N)
%   y0          : initial state [phi0; K0(:)]
%   T           : final simulation time
%   dt          : integration time step
%   opts        : retained for compatibility (unused)
%
% OUTPUTS
%   t_out : 1 x Ns time vector
%   phi   : N x Ns phase matrix
%   K     : N x N x Ns coupling tensor
%
% NOISE PARAMETERS
%   modelStruct.sigma_phi : additive Gaussian noise amplitude
%                           for phases
%   modelStruct.sigma_K   : additive Gaussian noise amplitude
%                           for coupling coefficients
%
% SDE:
%   dphi = f_phi dt + sigma_phi dW_phi
%   dK   = f_K dt   + sigma_K dW_K

    N = modelStruct.N;

    sigma_phi = modelStruct.sigma_phi;
    sigma_K   = modelStruct.sigma_K;

    if T <= 0 || dt <= 0
        error('T and dt must be positive.');
    end

    if sigma_phi < 0 || sigma_K < 0
        error('Noise amplitudes must be nonnegative.');
    end

    y0 = y0(:);

    if numel(y0) ~= N + N^2
        error('y0 must have length N + N^2.');
    end

    % ---- Construct time vector ----
    nSteps = ceil(T/dt);

    t_out = min((0:nSteps)*dt, T);
    t_out(end) = T;

    Ns = length(t_out);

    % ---- Allocate solution ----
    y = zeros(Ns, N + N^2);
    y(1,:) = y0.';

    % ---- Euler-Maruyama integration ----
    for k = 1:Ns-1

        h = t_out(k+1) - t_out(k);

        % Deterministic drift
        drift = kuramoto_rhs(t_out(k), y(k,:).', modelStruct);

        % Independent additive Gaussian noise
        dW_phi = sqrt(h) * randn(N,1);
        dW_K   = sqrt(h) * randn(N^2,1);

        % Combined stochastic increment
        noise = [sigma_phi * dW_phi;
                 sigma_K   * dW_K];

        % Euler-Maruyama update
        y(k+1,:) = (y(k,:).' + h*drift + noise).';

    end

    % ---- Extract phases and coupling matrices ----
    phi = y(:,1:N).';

    K = reshape(y(:,N+1:end).', ...
                [N, N, Ns]);

end
