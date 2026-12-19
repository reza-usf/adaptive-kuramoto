function [dydt] = kuramoto_rhs(~, states, modelStruct)
%KURAMOTO_RHS  Right-hand side of the adaptive Kuramoto model.
%
%   DYDT = KURAMOTO_RHS(T, STATES, MODELSTRUCT) returns the time
%   derivatives of the oscillator phases and coupling matrix for the
%   generalized Kuramoto model of
%
%       Seliger, Young & Tsimring (2002), Phys. Rev. E 65, 041906.
%
%   The model is
%
%       dphi_i/dt = omega_i - (1/N) * sum_j K_ij * F(phi_i - phi_j)
%       dK_ij/dt  = eps * ( alpha * G(phi_i - phi_j) - K_ij )   (adaptive)
%       dK_ij/dt  = 0                                          (frozen)
%
%   STATE VECTOR LAYOUT
%       STATES = [ phi_1 ; ... ; phi_N ; K_11 ; K_12 ; ... ; K_NN ]
%   length N + N^2. The K matrix is stored in row-major order:
%   K(i,j) sits at index N + (i-1)*N + j.
%
%   MODELSTRUCT must contain
%       N        : number of oscillators
%       omega    : N x 1 natural frequencies
%       F        : function handle, 2*pi-periodic coupling function
%                  (Seliger et al. use F(phi) = sin(phi))
%       G        : function handle, 2*pi-periodic adaptation function
%                  (Seliger et al. use G(phi) = cos(phi))
%       adaptive : logical; if true K evolves, if false K is frozen
%       eps      : slow adaptation rate (0 < eps << 1 for fast-slow regime)
%       alpha    : adaptation amplitude
%
%   INPUTS
%       T           : current time; unused here because the model is
%                     autonomous. Present because MATLAB's ODE solvers
%                     require the RHS signature (t, y).
%       STATES      : (N + N^2) x 1 state vector
%       MODELSTRUCT : parameter struct as described above
%
%   OUTPUT
%       DYDT        : (N + N^2) x 1 vector of time derivatives
%
%   SIGN CONVENTION
%   The call below uses phi' - phi to build the N x N matrix of
%   differences D(i,j) = phi_j - phi_i, whereas the paper writes
%   sin(phi_i - phi_j). Since sin is odd, sin(phi_j - phi_i) =
%   -sin(phi_i - phi_j); the leading plus sign in
%       dphi = omega + (1/N)*sum( K .* F(phi' - phi), 2 )
%   therefore gives the same right-hand side as the paper's minus-sign
%   convention. Both forms are equivalent.
%
%   VECTORIZATION
%   - phi' - phi           : N x N matrix of all pairwise differences
%   - F(phi' - phi)        : elementwise application of the coupling
%   - K .* F(...)          : each pair weighted by its coupling
%   - sum(..., 2)          : sum over j for each i (row sums)
%   - The K update is a single elementwise matrix expression.
%   This makes the RHS O(N^2) per evaluation with no nested loops, which
%   is important because ode15s calls the RHS thousands of times.
%
%   SEE ALSO
%       simulate_kuramoto, animate_kuramoto, analyze_cluster

    % Unpack state
    N   = modelStruct.N;
    phi = states(1:N);
    K   = reshape(states(N+1:end), N, N);

    % ---- Phase dynamics (vectorized) ----
    % Note: phi' - phi gives D(i,j) = phi_j - phi_i. See the sign
    % convention note in the help block above.
    dphi = modelStruct.omega + (1/N) * sum( K .* modelStruct.F(phi' - phi), 2 ) + modelStruct.sigma_phi * randn(N,1);

    % ---- Coupling dynamics (vectorized) ----
    if modelStruct.adaptive
        % Hebbian adaptation: the driving term G(phi_i - phi_j) is the
        % target value toward which K_ij relaxes on the slow time scale
        % 1/eps. With G = cos, in-phase pairs strengthen (target = alpha)
        % and out-of-phase pairs weaken (target = -alpha).
        dK = modelStruct.eps * ( modelStruct.alpha * modelStruct.G(phi - phi') - K ) + modelStruct.sigma_K * randn(N);
    else
        % Frozen-coupling limit: K is a fixed parameter, not a state
        dK = zeros(N);
    end

    % Concatenate into a single column vector for the ODE solver
    dydt = [dphi; dK(:)];
end