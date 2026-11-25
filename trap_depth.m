
% function [trap_x, trap_y, trap_z, trap_x2] = trap_depth(nx, T, beam,F0,params)
% % trap_depth  Compute trap depths for a given radius r
% % 
% % Inputs:
% %   nx        – number of grid points along each axis
% %   r         – particle radius [m]
% %   nparticle – refractive index 
% %   T matrix
% %   beam
% %
% % Outputs:
% %   trap_x, trap_y, trap_z  – trap depths (k_B T units)
% 
%     %% Constants and parameters
%     tempK = 300;
%     kB    = 1.380649e-23;
%     kBT   = kB * tempK;
%     %% --- XY slice ---
%     xrange = linspace(-1.5, 1.5, nx) * params.wl_0;
%     yrange = xrange;
%     [XX, YY] = meshgrid(xrange, yrange);
%     xyz = [XX(:), YY(:), zeros(numel(XX),1)].';
% 
%     Fv = F0 * ott.forcetorque(beam, T, 'position', xyz);
%     Fx = reshape(Fv(1,:), size(XX));
%     Fy = reshape(Fv(2,:), size(XX));
% 
% 
% 
%     % center index
%     [~, ix0] = min(abs(xrange));
%     [~, iy0] = min(abs(yrange));
% 
%     % axis forces
%     Fx_line = Fx(iy0, :); 
%     Fy_line = Fy(:, ix0);
% 
%     % potentials
%     Ux = -cumtrapz(xrange, Fx_line) / kBT;
%     Ux = Ux - Ux(ix0);
%     Uy = -cumtrapz(yrange, Fy_line) / kBT;
%     Uy = Uy - Uy(iy0);
% 
%     % figure;
%     % % ---- X direction ----
%     % subplot(2,1,1)
%     % yyaxis left
%     % plot(xrange/wl_0, Fx_line, 'LineWidth', 1.5)
%     % ylabel('F_x')
%     % 
%     % yyaxis right
%     % plot(xrange/wl_0, Ux, 'LineWidth', 1.5)
%     % ylabel('U_x / k_B T')
%     % 
%     % xlabel('x / \lambda')
%     % title('X  (force & potential)')
%     % grid on
%     % 
%     % % ---- Y direction ----
%     % subplot(2,1,2)
%     % yyaxis left
%     % plot(yrange/wl_0, Fy_line, 'LineWidth', 1.5)
%     % ylabel('F_y')
%     % 
%     % yyaxis right
%     % plot(yrange/wl_0, Uy, 'LineWidth', 1.5)
%     % ylabel('U_y / k_B T')
%     % 
%     % xlabel('y / \lambda')
%     % title('Y (force & potential)')
%     % grid on
% 
%     % trap depths
%     trap_x = computeTrapDepth(Ux, xrange, 0.3 * params.wl_0);
%     trap_y = computeTrapDepth(Uy, yrange, 0.3 * params.wl_0);
% 
% 
%     %% --- XZ slice ---
%     zrange = xrange;
%     [XX, ZZ] = meshgrid(xrange, zrange);
%     xyz = [XX(:), zeros(numel(XX),1), ZZ(:)].';
% %%
%     Fv = F0 * ott.forcetorque(beam, T, 'position', xyz);
%     Fx = reshape(Fv(1,:), size(XX));
%     Fz = reshape(Fv(3,:), size(XX));
% 
% 
% %%
% 
%     [~, ix0] = min(abs(xrange));
%     [~, iz0] = min(abs(zrange));
% 
%     %Fx_line = Fx(iz0, :);
%     Fz_line = Fz(:, ix0);
%     Fz_line= Fz_line + params.bias_force;
%     %Ux2 = -cumtrapz(xrange, Fx_line) / kBT;
%     Uz  = -cumtrapz(zrange, Fz_line) / kBT;
% 
%     %Ux2 = Ux2 - Ux2(ix0);
%     Uz  = Uz - Uz(iz0);
% 
%     % figure()
%     % yyaxis left
%     % plot(zrange/wl_0, Fz_line, 'LineWidth', 1.5)
%     % ylabel('F_z')
%     % 
%     % yyaxis right
%     % plot(zrange/wl_0, Uz, 'LineWidth', 1.5)
%     % ylabel('U_z / k_B T')
%     % 
%     % xlabel('z / \lambda')
%     % title('z (force & potential)')
%     % grid on
% 
%     % In the XZ section:
%     trap_z  = computeTrapDepth(Uz,  zrange, 1 * params.wl_0);
%     trap_x2 = 1;% computeTrapDepth(Ux2, xrange, 0.2 * params.wl_0);
% 
% end
% 
% 
% function depth = computeTrapDepth(Ux, xrange, search_radius)
% % Finds trap depth only within ±search_radius of x=0 
% 
%     %% --- Restrict everything to the search window around zero ---
%     in_window = abs(xrange) <= search_radius;
%     xrange_w  = xrange(in_window);
%     Ux_w      = Ux(in_window);
% 
%     if isempty(xrange_w)
%         warning('computeTrapDepth: search_radius too small, no points in window.');
%         depth = 0;
%         return;
%     end
% 
%     %% --- Find minimum within window ---
%     %[Umin, ix_trap_w] = min(Ux_w)
% 
%     % Find local minima
%     is_min = islocalmin(Ux_w);
%     ix_trap_w = find(is_min);
%     if isempty(ix_trap_w)
%         depth = 0;
%         warning('No local minimum found.');
%         return;
%     end
%     ix_trap_w = ix_trap_w(1);
%     Umin = Ux_w(ix_trap_w);
%     x_trap = xrange_w(ix_trap_w);
% 
% 
%     %% --- Find maxima on each side within window ---
%     Ux_left  = Ux_w(1 : ix_trap_w);
%     Ux_right = Ux_w(ix_trap_w : end);
% 
%     [max_left,  ~] = max(Ux_left);
%     [max_right, ~] = max(Ux_right);
% 
%     trap_depth_left  = max_left  - Umin;
%     trap_depth_right = max_right - Umin;
% 
%     %% --- Threshold check ---
%     threshold = 0.1;  % kBT
% 
%     has_trap_left  = trap_depth_left  > threshold;
%     has_trap_right = trap_depth_right > threshold;
% 
%     fprintf('Trap at x=%.3e | left: %.3f kBT (%s) | right: %.3f kBT (%s)\n', ...
%         x_trap, ...
%         trap_depth_left,  ternary(has_trap_left,  'yes', 'no'), ...
%         trap_depth_right, ternary(has_trap_right, 'yes', 'no'));
% 
%     if has_trap_left && has_trap_right
%         depth = min(trap_depth_left, trap_depth_right);
%     else
%         depth = 0;
%     end
% end
% 
% function out = ternary(cond, valTrue, valFalse)
%     if cond
%         out = valTrue;
%     else
%         out = valFalse;
%     end
% end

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

    %% --- X potential ---
    Fx_line = Fx_precomp(:).';
    Ux = -cumtrapz(xrange, Fx_line) / kBT;
    Ux = Ux - Ux(ix0);
    trap_x = computeTrapDepth(Ux, xrange, 0.3 * params.wl_0);

    %% --- Y potential ---
    Fy_line = Fy_precomp(:).';
    Uy = -cumtrapz(yrange, Fy_line) / kBT;
    Uy = Uy - Uy(iy0);
    trap_y = computeTrapDepth(Uy, yrange, 0.3 * params.wl_0);

    %% --- Z potential ---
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

    %% --- Find minimum within window around zero ---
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

    %% --- Find the trap index in the FULL range ---
    [~, ix_trap_full] = min(abs(xrange - x_trap));

    %% --- Search maxima over the FULL range on each side ---
    Ux_left  = Ux(1 : ix_trap_full);
    Ux_right = Ux(ix_trap_full : end);

    [max_left,  ~] = max(Ux_left);
    [max_right, ~] = max(Ux_right);

    trap_depth_left  = max_left  - Umin;
    trap_depth_right = max_right - Umin;

    %% --- Threshold check ---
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