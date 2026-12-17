function [t_out, phi, K] = simulate_kuramoto(modelStruct, y0, T, dt, opts)
%SIMULATE_KURAMOTO Integrate the Kuramoto model on [0, T] sampled at dt.
%
%   [t_out, phi, K] = SIMULATE_KURAMOTO(modelStruct, y0, T, dt)
%   [t_out, phi, K] = SIMULATE_KURAMOTO(modelStruct, y0, T, dt, opts)
%
%   INPUTS
%       modelStruct : parameter struct for kuramoto_rhs (must contain N)
%       y0          : initial state [phi0; K0(:)] of length N + N^2
%       T           : final time (scalar, T > 0)
%       dt          : sample time (scalar, 0 < dt <= T)
%       opts        : (optional) odeset options; defaults to
%                     RelTol=1e-6, AbsTol=1e-8
%
%   OUTPUTS
%       t_out : 1 x Ns time vector (starts at 0, ends exactly at T)
%       phi   : N x Ns matrix of phases (row i, column k = phi_i(t_k))
%       K     : N x N x Ns tensor of coupling matrices (K(:,:,k) = K(t_k))
%
%   NOTES
%   - The solver's internal step size is chosen adaptively by ode15s; dt
%     only sets the OUTPUT sampling. This is the right interpretation for
%     "sample time" in an ODE context.
%   - tspan is forced to include T exactly even if T is not a multiple
%     of dt; the last sample is therefore at t = T, and the last interval
%     may be shorter than dt.
%   - If dt is very small and T is large, memory can grow as N^2 * Ns.
%     In that case pass dt_coarse and interpolate, or subsample afterwards.
%   - If you find ode15s slow because of many forced output points,
%     integrate with tspan = [0 T] and interp1 the result onto 0:dt:T
%     (shown in the "faster variant" below).

    if nargin < 5 || isempty(opts)
        opts = odeset('RelTol', 1e-6, 'AbsTol', 1e-8);
    end

    N = modelStruct.N;

    % ---- Build output time vector that ends exactly at T ----
    if dt <= 0 || T <= 0
        error('T and dt must be positive scalars.');
    end
    t_out = 0:dt:T;
    if t_out(end) < T
        t_out(end+1) = T;          % force exact endpoint
    end

    % ---- Integrate ----
    [t_out, y] = ode15s(@(t,y) kuramoto_rhs(t,y,modelStruct), ...
                        t_out, y0, opts);

    % ---- Reshape to (N, Ns) and (N, N, Ns) ----
    phi = y(:, 1:N).';                                  % N   x Ns
    K   = reshape(y(:, N+1:end).', [N, N, size(y,1)]);   % N x N x Ns
end