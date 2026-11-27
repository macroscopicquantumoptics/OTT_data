
function [trap_x, trap_y, trap_z, trap_x2] = trap_depth(params, ...
                                                          Fx_precomp, Fy_precomp, ...
                                                          Fz_precomp, range_precomp)
    %% Constants
    tempK = 300;
    kB    = 1.380649e-23;
    kBT   = kB * tempK;

    xrange = range_precomp(:).';
    yrange = xrange;
    zrange = xrange;

    [~, ix0] = min(abs(xrange));
    [~, iy0] = min(abs(yrange));
    [~, iz0] = min(abs(zrange));

    %% X potential 
    Fx_line = Fx_precomp(:).';
    Ux = -cumtrapz(xrange, Fx_line) / kBT;
    Ux = Ux - Ux(ix0);
    trap_x = computeTrapDepth(Ux, xrange, 0.3 * params.wl_0);

    %% Y potential
    Fy_line = Fy_precomp(:).';
    Uy = -cumtrapz(yrange, Fy_line) / kBT;
    Uy = Uy - Uy(iy0);
    trap_y = computeTrapDepth(Uy, yrange, 0.3 * params.wl_0);

    %% Z potential 
    Fz_line = Fz_precomp(:).';
    Uz = -cumtrapz(zrange, Fz_line) / kBT;
    Uz = Uz - Uz(iz0);
    trap_z = computeTrapDepth(Uz, zrange, 1 * params.wl_0);

    trap_x2 = 1;
    % figure()
    % yyaxis left
    % plot(xrange/params.wl_0, Fx_line, 'LineWidth', 1.5)
    % ylabel('F_x')
    % 
    % yyaxis right
    % plot(xrange/params.wl_0, Ux, 'LineWidth', 1.5)
    % ylabel('U_x / k_B T')
    % 
    % xlabel('x / \lambda')
    % title('X  (force & potential)')
    % 
    % set(gca,'Fontsize',24)
    % grid on
    % figure()
    % yyaxis left
    % plot(zrange/params.wl_0, Fz_line, 'LineWidth', 1.5)
    % ylabel('F_z')
    % 
    % yyaxis right
    % plot(zrange/params.wl_0, Uz, 'LineWidth', 1.5)
    % ylabel('U_z / k_B T')
    % 
    % xlabel('z / \lambda')
    % title('z (force & potential)')
    % set(gca,'Fontsize',24)
    % grid on

end
function depth = computeTrapDepth(Ux, xrange, search_radius)

    %% Find minimum within window around zero
    in_window = abs(xrange) <= search_radius;
    xrange_w  = xrange(in_window);
    Ux_w      = Ux(in_window);

    if isempty(xrange_w)
        warning('computeTrapDepth: search_radius too small, no points in window.');
        depth = 0;
        return;
    end

    is_min = islocalmin(Ux_w);
    ix_trap_w = find(is_min);
    if isempty(ix_trap_w)
        depth = 0;
        warning('No local minimum found.');
        return;
    end
    ix_trap_w = ix_trap_w(1);
    Umin = Ux_w(ix_trap_w);
    x_trap = xrange_w(ix_trap_w);

    %%  Find the trap index in the FULL range 
    [~, ix_trap_full] = min(abs(xrange - x_trap));

    %%  Search maxima over the FULL range on each side 
    Ux_left  = Ux(1 : ix_trap_full);
    Ux_right = Ux(ix_trap_full : end);

    [max_left,  ~] = max(Ux_left);
    [max_right, ~] = max(Ux_right);

    trap_depth_left  = max_left  - Umin;
    trap_depth_right = max_right - Umin;

    %%  Threshold check 
    threshold = 0.1;  % kBT

    has_trap_left  = trap_depth_left  > threshold;
    has_trap_right = trap_depth_right > threshold;

    fprintf('Trap at x=%.3e | left: %.3f kBT (%s) | right: %.3f kBT (%s)\n', ...
        x_trap, ...
        trap_depth_left,  ternary(has_trap_left,  'yes', 'no'), ...
        trap_depth_right, ternary(has_trap_right, 'yes', 'no'));

    if has_trap_left && has_trap_right
        depth = min(trap_depth_left, trap_depth_right);
    else
        depth = 0;
    end
end

function out = ternary(cond, valTrue, valFalse)
    if cond
        out = valTrue;
    else
        out = valFalse;
    end
end