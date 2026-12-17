function animate_kuramoto(phi, K, options)
%ANIMATE_KURAMOTO  Animated visualization of Kuramoto phase and coupling dynamics.
%
%   FIGURE OVERVIEW
%   Two figures are produced:
%
%     Figure 1 (left):
%       N unit circles arranged on a large ring. Inside each circle a
%       radius vector rotates with the instantaneous phase phi(i,t).
%       Lines between circles show K(i,j,t) as color, running from
%       light red (weak) to dark red (strong). A vertical heatmap
%       legend on the right shows the mapping from |K_ij| to color.
%
%     Figure 2 (right):
%       The Kuramoto order parameter z(t) = r(t) * exp(i*psi(t)) =
%       (1/N) * sum_j exp(i*phi_j(t)) drawn as a red vector inside a
%       unit circle. Individual oscillator phasors are shown as faint
%       blue dots so the mean vector can be seen to emerge from them.
%
%   INPUTS
%       phi : N x T matrix of phases (row i, column t = phi_i(t_k))
%       K   : N x N x T tensor of coupling matrices (K(:,:,t) = K(t_k))
%
%   OPTIONS (optional struct; missing fields take defaults; field names
%   are case-insensitive)
%       frameRate    : animation frame rate, fps (default 20; 0 = fast)
%       frameStep    : display every frameStep-th time sample (default 1)
%       colorMax     : value of |K| mapped to darkest red
%                      (default: max |K| over all times and pairs)
%       showLabels   : show oscillator numbers next to circles (default true)
%       loop         : repeat animation when finished (default false)
%
%       GIF EXPORT
%       saveGif      : filename to save animation as GIF, e.g. 'kuramoto.gif'.
%                      Empty (default) disables export. GIF is written during
%                      the first pass through the animation. If loop=true,
%                      only the first pass is captured.
%       gifFig       : which figure(s) to capture (default 'main')
%                      'main'  -> Figure 1 only (phase / coupling panel)
%                      'op'    -> Figure 2 only (order parameter panel)
%                      'both'  -> side-by-side composite of both figures
%       gifFps       : GIF playback frame rate (default: min(frameRate, 25),
%                      or 12 if frameRate == 0)
%       gifLoop      : true (default) = GIF loops forever; false = play once
%       gifMaxFrames : maximum number of GIF frames to save (default Inf)
%
%   EXAMPLE
%       [t, phi, K] = simulate_kuramoto(modelStruct, y0, T, dt, opts);
%
%       % Show animation only
%       animate_kuramoto(phi, K, struct('frameRate', 25, 'frameStep', 1));
%
%       % Save GIF of the main figure
%       animate_kuramoto(phi, K, struct( ...
%           'saveGif',   'kuramoto_phase.gif', ...
%           'gifFps',    15, ...
%           'frameStep', 10));
%
%   SEE ALSO
%       kuramoto_rhs, simulate_kuramoto

    % ------------------------------------------------------------------
    % 0. Argument parsing and basic checks
    % ------------------------------------------------------------------
    if nargin < 3, options = struct(); end

    % ---- Normalize field names to canonical camelCase (case-insensitive) ----
    canonical = { ...
        'framerate',    'frameRate'; ...
        'framestep',    'frameStep'; ...
        'colormax',     'colorMax'; ...
        'showlabels',   'showLabels'; ...
        'loop',         'loop'; ...
        'savegif',      'saveGif'; ...
        'giffig',       'gifFig'; ...
        'giffps',       'gifFps'; ...
        'gifloop',      'gifLoop'; ...
        'gifmaxframes', 'gifMaxFrames'};

    f = fieldnames(options);
    for k = 1:numel(f)
        lowername = lower(f{k});
        idx = find(strcmp(canonical(:,1), lowername), 1);
        if ~isempty(idx) && ~strcmp(f{k}, canonical{idx,2})
            options.(canonical{idx,2}) = options.(f{k});
            options = rmfield(options, f{k});
        end
    end

    % ---- Defaults ----
    if ~isfield(options, 'frameRate'),    options.frameRate    = 20;    end
    if ~isfield(options, 'frameStep'),    options.frameStep    = 1;     end
    if ~isfield(options, 'colorMax'),     options.colorMax     = [];    end
    if ~isfield(options, 'showLabels'),   options.showLabels   = true;  end
    if ~isfield(options, 'loop'),         options.loop         = false; end
    if ~isfield(options, 'saveGif'),      options.saveGif      = '';    end
    if ~isfield(options, 'gifFig'),       options.gifFig       = 'main';end
    if ~isfield(options, 'gifFps'),       options.gifFps       = [];    end
    if ~isfield(options, 'gifLoop'),      options.gifLoop      = true;  end
    if ~isfield(options, 'gifMaxFrames'), options.gifMaxFrames = Inf;   end

    saveGifOn = ~isempty(options.saveGif);
    if saveGifOn
        if ~ismember(options.gifFig, {'main', 'op', 'both'})
            error('animate_kuramoto: gifFig must be ''main'', ''op'' or ''both''.');
        end
        if isempty(options.gifFps)
            if options.frameRate > 0
                gifFps = min(options.frameRate, 25);
            else
                gifFps = 12;
            end
        else
            gifFps = options.gifFps;
        end
        gifFps   = max(1, min(100, gifFps));
        gifDelay = 1 / gifFps;
        if options.gifLoop, gifLoopCount = Inf; else, gifLoopCount = 1; end
    end

    [N, T] = size(phi);
    if N > 25
        error('animate_kuramoto: this visualization supports N <= 25 (got N=%d).', N);
    end
    if size(K,1) ~= N || size(K,2) ~= N || size(K,3) ~= T
        error('animate_kuramoto: K must be %dx%dx%d, got %dx%dx%d.', ...
              N, N, T, size(K,1), size(K,2), size(K,3));
    end

    % ------------------------------------------------------------------
    % 1. Layout: N unit circles on a big ring
    % ------------------------------------------------------------------
    if N == 1
        R_big   = 0;
        centers = [0, 0];
        theta_i = 0;
    else
        R_big   = 1.3 / sin(pi/N);
        theta_i = 2*pi*(0:N-1)' / N + pi/2;
        centers = R_big * [cos(theta_i), sin(theta_i)];
    end
    L = R_big + 1.7;

    % ------------------------------------------------------------------
    % 2. Symmetrize K, set the color scale
    % ------------------------------------------------------------------
    K_sym = 0.5 * (K + permute(K, [2 1 3]));
    if isempty(options.colorMax)
        kmax = max(abs(K_sym(:)));
        if kmax == 0, kmax = 1; end
    else
        kmax = options.colorMax;
    end

    % ------------------------------------------------------------------
    % 3. Colormap: light red -> dark red
    % ------------------------------------------------------------------
    nC    = 256;
    light = [1.00, 0.82, 0.82];
    dark  = [0.55, 0.00, 0.00];
    s     = linspace(0, 1, nC)';
    cmap  = (1-s) .* light + s .* dark;

    % ------------------------------------------------------------------
    % 4. Figure 1: phase / coupling panel
    % ------------------------------------------------------------------
    fig = figure('Name', 'Kuramoto phase / coupling animation', ...
                 'Color', 'w', 'NumberTitle', 'off');
    ax  = axes('Parent', fig, 'Position', [0.04 0.08 0.74 0.84]);
    hold(ax, 'on');
    axis(ax, 'equal');
    axis(ax, 'off');
    xlim(ax, [-L, L]);
    ylim(ax, [-L, L]);

    th = linspace(0, 2*pi, 120);
    for i = 1:N
        plot(ax, centers(i,1) + cos(th), centers(i,2) + sin(th), ...
             'k-', 'LineWidth', 0.8);
        if options.showLabels
            lbl = (R_big + 1.3) * [cos(theta_i(i)), sin(theta_i(i))];
            if N == 1, lbl = [0, 1.3]; end
            text(ax, lbl(1), lbl(2), sprintf('%d', i), ...
                 'HorizontalAlignment', 'center', 'FontSize', 9);
        end
    end

    edge_h = gobjects(N, N);
    for i = 1:N
        for j = i+1:N
            edge_h(i,j) = plot(ax, ...
                [centers(i,1), centers(j,1)], ...
                [centers(i,2), centers(j,2)], ...
                '-', 'LineWidth', 2.0, 'Color', light);
        end
    end

    vec_h = gobjects(N, 1);
    for i = 1:N
        vec_h(i) = quiver(ax, centers(i,1), centers(i,2), 0, 0, 0, ...
            'Color', [0.10 0.25 0.75], 'LineWidth', 2.0, ...
            'MaxHeadSize', 0.25, 'AutoScale', 'off');
    end

    title_h = title(ax, '', 'FontSize', 11);

    % ------------------------------------------------------------------
    % 5. Heatmap legend
    % ------------------------------------------------------------------
    ax_leg   = axes('Parent', fig, 'Position', [0.81 0.22 0.06 0.58]);
    leg_grad = linspace(0, kmax, nC)';
    imagesc(ax_leg, leg_grad);
    colormap(ax_leg, cmap);
    set(ax_leg, 'XTick', [], 'YDir', 'normal', 'FontSize', 9);
    ytick_rows = linspace(1, nC, 5);
    ytick_vals = linspace(0, kmax, 5);
    set(ax_leg, 'YTick', ytick_rows, ...
        'YTickLabel', arrayfun(@(v) sprintf('%.2f', v), ...
                               ytick_vals, 'UniformOutput', false));
    ylabel(ax_leg, '|K_{ij}|', 'FontSize', 10);
    title(ax_leg,  'Coupling', 'FontSize', 10);
    box(ax_leg, 'on');

    % ------------------------------------------------------------------
    % 5b. Figure 2: Kuramoto order parameter
    % ------------------------------------------------------------------
    fig2 = figure('Name', 'Kuramoto order parameter r e^{i\psi}', ...
                  'Color', 'w', 'NumberTitle', 'off');
    ax2  = axes('Parent', fig2, 'Position', [0.12 0.10 0.76 0.80]);
    hold(ax2, 'on');
    axis(ax2, 'equal');
    axis(ax2, 'off');
    xlim(ax2, [-1.30, 1.30]);
    ylim(ax2, [-1.30, 1.30]);

    th_op = linspace(0, 2*pi, 240);
    plot(ax2, cos(th_op), sin(th_op), 'k-', 'LineWidth', 1.5);
    plot(ax2, [-1.30 1.30], [0 0], 'k:', 'LineWidth', 0.5);
    plot(ax2, [0 0], [-1.30 1.30], 'k:', 'LineWidth', 0.5);

    osc_dots = scatter(ax2, cos(phi(:,1)), sin(phi(:,1)), 28, ...
        [0.30 0.50 0.90], 'filled', 'MarkerFaceAlpha', 0.35);

    op_vec = quiver(ax2, 0, 0, 1, 0, 0, ...
        'Color', [0.85 0.10 0.10], 'LineWidth', 2.8, ...
        'MaxHeadSize', 0.30, 'AutoScale', 'off');

    op_tip = plot(ax2, 1, 0, 'o', ...
        'MarkerFaceColor', [0.85 0.10 0.10], ...
        'MarkerEdgeColor', 'k', 'MarkerSize', 7);

    op_title = title(ax2, '', 'FontSize', 11);

    % ------------------------------------------------------------------
    % 6. Animation loop
    % ------------------------------------------------------------------
    frame_idxs = 1:options.frameStep:T;
    if frame_idxs(end) ~= T, frame_idxs(end+1) = T; end
    nFrames = numel(frame_idxs);

    keep_going      = true;
    passCounter     = 0;                   % count passes through the loop
    gifFrameCounter = 0;                   % count frames written to GIF

    while keep_going
        passCounter = passCounter + 1;

        for f = 1:nFrames
            t = frame_idxs(f);

            % -- Update rotating vectors in Figure 1 --
            u = cos(phi(:, t));
            v = sin(phi(:, t));
            for i = 1:N
                set(vec_h(i), 'UData', u(i), 'VData', v(i));
            end

            % -- Update edge colors --
            for i = 1:N
                for j = i+1:N
                    kv  = abs(K_sym(i,j,t));
                    idx = max(1, min(nC, round(kv / kmax * (nC-1)) + 1));
                    set(edge_h(i,j), 'Color', cmap(idx, :));
                end
            end

            set(title_h, 'String', ...
                sprintf('frame %d / %d   (t-index %d)', f, nFrames, t));

            % -- Update order parameter in Figure 2 --
            z   = mean(exp(1i * phi(:, t)));
            r   = abs(z);
            psi = angle(z);

            set(op_vec,  'UData', r*cos(psi), 'VData', r*sin(psi));
            set(op_tip,  'XData', r*cos(psi), 'YData', r*sin(psi));
            set(osc_dots, 'XData', cos(phi(:, t)), ...
                          'YData', sin(phi(:, t)));
            set(op_title, 'String', sprintf( ...
                'r = %.3f,   \\psi = %.2f rad   (t-index %d)', ...
                r, psi, t));

            % -- Render current state --
            drawnow;

            % -- GIF capture (only during the first pass) --
            if saveGifOn && passCounter == 1
                if gifFrameCounter < options.gifMaxFrames
                    switch options.gifFig
                        case 'main'
                            frame = getframe(fig);
                        case 'op'
                            frame = getframe(fig2);
                        case 'both'
                            frame = captureSideBySide(fig, fig2);
                    end

                    [im, map] = rgb2ind(frame.cdata, 256);

                    if gifFrameCounter == 0
                        imwrite(im, map, options.saveGif, 'gif', ...
                            'LoopCount', gifLoopCount, ...
                            'DelayTime', gifDelay);
                    else
                        imwrite(im, map, options.saveGif, 'gif', ...
                            'WriteMode', 'append', ...
                            'DelayTime', gifDelay);
                    end

                    gifFrameCounter = gifFrameCounter + 1;
                end
            end

            % -- Pace the animation (skip if GIF is being written) --
            if ~saveGifOn && options.frameRate > 0
                pause(1 / options.frameRate);
            end
        end

        % -- End-of-pass message --
        if saveGifOn && passCounter == 1 && gifFrameCounter > 0
            fprintf('animate_kuramoto: wrote %d GIF frames to %s\n', ...
                    gifFrameCounter, options.saveGif);
        end

        keep_going = options.loop;
    end
end

% =====================================================================
% Local helper: composite two figures side-by-side into one GIF frame
% =====================================================================
function frame = captureSideBySide(fig1, fig2)
%CAPTURESIDEBYSIDE  Combine two figure captures horizontally into one frame.

    f1 = getframe(fig1);
    f2 = getframe(fig2);
    a1 = f1.cdata;
    a2 = f2.cdata;

    [h1, w1, ~] = size(a1);
    [h2, w2, ~] = size(a2);

    gap = 10;
    h   = max(h1, h2);
    w   = w1 + gap + w2;

    frame.cdata = repmat(uint8(255), h, w, 3);
    frame.cdata(1:h1, 1:w1, :) = a1;

    top2 = floor((h - h2) / 2);
    frame.cdata(top2+1:top2+h2, w1+gap+1:w1+gap+w2, :) = a2;
end