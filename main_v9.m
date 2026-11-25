
% Master function for the force computation and analysis v9
%New: beam calculation happens on file buildtrapbeam.m , one can choose
%gaussian standing wave, bottle beam standing or nomral bottle beam
addpath('./ott-master');
clear variables
close all
baseDir = uigetdir(pwd, 'Select Base Folder for ALL results');
if baseDir == 0
    error('No folder selected. Exiting.');  % user pressed Cancel
end
materialSweep = {
%   name       R_start(nm)  R_end(nm)  N_points
    %'mote2',   220,         265,       300;
    %'wse2',    270,         315,       300;
     'ws2',     300,         301,       2;
    %'mose2',   255,         300,       300;
    %'mos2',    285,         330,       3;
    % 'si',     285,         315,       10;
};
%BIAS NEEDS TO BE NEGATIVE!!
% bias_sweep = [-0.1,-0.2,-0.3,-0.4,-0.5,-0.6,-0.7,-0.8,-0.9,-1,-1.1,-1.3,-1.6,-1.9] * 1e-12;  % [N]  values to test
bias_sweep = [-0.1]*1e-12;

for matIdx = 1:size(materialSweep, 1)

    matName   = materialSweep{matIdx, 1};
    R_start   = materialSweep{matIdx, 2} * 1e-9;
    R_end     = materialSweep{matIdx, 3} * 1e-9;
    N_r       = materialSweep{matIdx, 4};

    fprintf('\n==============================\n');
    fprintf('  Material: %s  (%d/%d)\n', matName, matIdx, size(materialSweep,1));
    fprintf('==============================\n');

    params = getMaterialParams(matName);

    % ── General parameters ──────────────────────────────────────────────
    params.c      = 3e8;
    params.eps_0  = 8.85e-12;
    params.mu_0   = 1.26e-6;
    params.n_medium = 1;
    params.Z      = 377 / params.n_medium;
    params.wl_0   = 1550e-9;
    params.Nmax   = 20;
    params.h      = 6.626e-34;
    params.k_B    = 1.381e-23;
    params.sigma  = 5.670e-8;
    params.T_env  = 300;
    params.hbar   = 1.05457182e-34;
    % NOTE: params.bias_force is set inside the bias loop below

    k = 2 * pi / params.wl_0;

    params.Gaussian_LGaussian = 1;

    % ── Trap type selection ─────────────────────────────────────────────
    %
    %   'bottle_single'     - original single-sided (traveling) bottle beam
    %   'gaussian_standing' - counter-propagating Gaussian standing wave
    %   'bottle_standing'   - counter-propagating bottle-beam standing wave
    params.trapType = 'bottle_single';   

    params.Qmoments_plot_flag = 0;
    params.beam_vis_flag      = 0;
    params.plane_flag         = 'axi';
    params.force_plot_flag    = 0;

    R_particle = linspace(R_start, R_end, N_r);

    % ════════════════════════════════════════════════════════════════════
    %  EXPENSIVE STEP: run force computation ONCE per radius
    %  (T-matrix, beam translation grid, scattering coefficients are all
    %   independent of bias force — only z_eq_comp and the x/y forces at
    %   that location change, so we re-evaluate those cheaply in the bias
    %   loop below.)
    % ════════════════════════════════════════════════════════════════════
    params.bias_force = 0;   % run with zero bias to get raw forces

    tic
    h_wait = waitbar(0, sprintf('[%s] Computing raw forces…', matName));
    for i = 1:length(R_particle)
        waitbar(i/length(R_particle), h_wait, ...
            sprintf('[%s] Radius %d of %d', matName, i, length(R_particle)));
        [z, Ftotz{i}, Ftotx{i}, Ftoty{i}, Fottx_comp_raw{i}, z_cart, ...
         Cs_scMDfull{i}, Cs_scEDfull{i}, Cs_scEQfull{i}, Cs_scMQfull{i}, ...
         Cs_abs_MD{i}, Cs_abs_ED{i}, Cs_abs_EQ{i}, Cs_abs_MQ{i}, beam, ...
         Cs_abs_tot_wl{i}, depths_raw{i}, a_at_1550{i}, b_at_1550{i}, ...
         inc_MDfull{i}, inc_EDfull{i}, inc_EQfull{i}, inc_MQfull{i}, ...
         Fottz_comp_raw{i}, depths_comp_raw{i}] = ...
            Force_in_BottleBeam_9(R_particle(i), params);
    end
    toc
    close(h_wait)
    % ── Mie coefficients at 1550 nm vs radius (unbiased, once per material) ────
    alpha_ed = zeros(length(R_particle), 1);
    alpha_md = zeros(length(R_particle), 1);
    alpha_eq = zeros(length(R_particle), 1);
    alpha_mq = zeros(length(R_particle), 1);
    
    for i = 1:length(R_particle)
        ai = a_at_1550{i};   % {Csca_ED, Csca_MD} at 1550 nm
        bi = b_at_1550{i};   % {Csca_EQ, Csca_MQ} at 1550 nm
        alpha_ed(i) = ai{1}; % a1 (electric dipole)
        alpha_md(i) = ai{2}; % b1 (magnetic dipole)
        alpha_eq(i) = bi{1}; % a2 (electric quadrupole)
        alpha_mq(i) = bi{2}; % b2 (magnetic quadrupole)
    end
    
    blueCol = [88, 151, 244] / 255;
    redCol  = [150,  30,  30] / 255;
    
    figure(232); clf;
    
    subplot(2, 1, 1)
    hold on
    plot(R_particle * 1e9, real(alpha_ed), '-',  'Color', blueCol,   'LineWidth', 3, 'DisplayName', 'ED  (a_1)')
    plot(R_particle * 1e9, real(alpha_md), '-',  'Color', redCol,    'LineWidth', 3, 'DisplayName', 'MD  (b_1)')
    plot(R_particle * 1e9, real(alpha_eq), '--', 'Color', blueCol,   'LineWidth', 3, 'DisplayName', 'EQ  (a_2)')
    plot(R_particle * 1e9, real(alpha_mq), '--', 'Color', redCol,    'LineWidth', 3, 'DisplayName', 'MQ  (b_2)')
    hold off
    ylabel('Re(a_n, b_n)')
    legend('Location', 'best')
    title(sprintf('%s — Mie coefficients at \\lambda_0 = 1550 nm', matName))
    set(gca, 'FontSize', 18)
    box on
    set(gca, 'XTickLabel', [])
    
    subplot(2, 1, 2)
    hold on
    plot(R_particle * 1e9, imag(alpha_ed), '-',  'Color', blueCol,   'LineWidth', 3, 'DisplayName', 'ED  (a_1)')
    plot(R_particle * 1e9, imag(alpha_md), '-',  'Color', redCol,    'LineWidth', 3, 'DisplayName', 'MD  (b_1)')
    plot(R_particle * 1e9, imag(alpha_eq), '--', 'Color', blueCol,   'LineWidth', 3, 'DisplayName', 'EQ  (a_2)')
    plot(R_particle * 1e9, imag(alpha_mq), '--', 'Color', redCol,    'LineWidth', 3, 'DisplayName', 'MQ  (b_2)')
    hold off
    xlabel('Particle radius (nm)')
    ylabel('Im(a_n, b_n)')
    legend('Location', 'best')
    set(gca, 'FontSize', 18)
    box on
    
    % Save immediately to the unbiased folder (created here, reused later)
    unbiasedDir_mie = fullfile(baseDir, sprintf('figs_%s_unbiased', matName));
    if ~exist(unbiasedDir_mie, 'dir'), mkdir(unbiasedDir_mie); end
    saveFiguresTagged(unbiasedDir_mie, matName, 'unbiased', 232);

    % ── Store raw (unbiased) z-force profiles ──────────────────────────
    Ftotz_raw = Ftotz;   % cell array, one entry per radius

    % ════════════════════════════════════════════════════════════════════
    %  BIAS SWEEP: loop over bias values, reuse cached raw forces
    % ════════════════════════════════════════════════════════════════════
    for biasIdx = 1:length(bias_sweep)

        currentBias = bias_sweep(biasIdx);
        params.bias_force = currentBias;

        fprintf('\n  >> Bias = %.2f pN (%d/%d)\n', ...
            currentBias*1e12, biasIdx, length(bias_sweep));

        % Output folder: one subfolder per material+bias combination
        biasPN = abs(currentBias) * 1e12;   % pN, for folder name
        biasSign = 'neg';
        if currentBias > 0, biasSign = 'pos'; end
        foldername = sprintf('figs_%s_Ri%dnm_Rf%dnm_%s%.1fpNbias', ...
            matName, round(R_start*1e9), round(R_end*1e9), biasSign, biasPN);
        outDir = fullfile(baseDir, foldername);
        if ~exist(outDir, 'dir'), mkdir(outDir); end

        % ── Apply bias to cached raw forces ───────────────────────────
        %    Ftotz already contains the raw z-force from the cache.
        %    We add the bias to get the compensated z-force.
        for i = 1:length(R_particle)
            Fottz{i} = Ftotz_raw{i};               % restore raw forces
            Fottz_comp{i} = Ftotz_raw{i};
            Fottz_comp{i}(3,:) = Ftotz_raw{i}(3,:) + currentBias;
        end

        % ── Re-run x/y force at the NEW z_eq_comp for this bias ───────
        %    This is fast (just OTT force at one z-slice per radius).
        F0 = 0.8 / 3e8;
        h_wait2 = waitbar(0, sprintf('[%s | bias=%.1fpN] x/y forces…', ...
            matName, currentBias*1e12));

        % Reload beam (it was overwritten in the last radius iteration above;
        % we need it for the force re-evaluation)
        params_tmp      = params;
        params_tmp.bias_force = 0;   % beam generation doesn't use bias

        % Rebuild beam once (same for all radii at this wavelength).
        % Uses params.trapType so this matches exactly the beam used in
        % the raw-force pass above (see buildTrapBeam.m).
        beam_sweep = buildTrapBeam(params_tmp);

        nz_ott   = 500;
        range_ott = linspace(-2, 2, nz_ott+2) * params.wl_0;

        for i = 1:length(R_particle)
            waitbar(i/length(R_particle), h_wait2, ...
                sprintf('[%s | %.1fpN] Radius %d/%d', matName, currentBias*1e12, i, length(R_particle)));

            % Find z_eq_comp for this bias (crossing closest to center, z=0)
            Fz_comp_i = Fottz_comp{i}(3,:);
            mid_idx_z = ceil(length(range_ott)/2);
            z_ind_neg  = find(diff(sign(Fz_comp_i)) < 0);
            if ~isempty(z_ind_neg)
                [~, closestZ] = min(abs(z_ind_neg - mid_idx_z));
                z_eq_comp_i = range_ott(z_ind_neg(closestZ));
            else
                z_eq_comp_i = 0;
            end


            T_sweep = ott.Tmatrix.simple('sphere', R_particle(i), ...
                'wavelength0', params.wl_0, 'index_medium', params.n_medium, ...
                'index_particle', params.n_particle, 'Nmax', params.Nmax);

            % x-force line at z = z_eq_comp
            x_ott_comp = [range_ott(:)  zeros(size(range_ott(:)))  ...
                           z_eq_comp_i * ones(size(range_ott(:)))].';
            y_ott_comp = [zeros(size(range_ott(:)))  range_ott(:)  ...
                           z_eq_comp_i * ones(size(range_ott(:)))].';
            beam_sweep.basis = 'regular';

            Fottx_comp{i} = F0 * ott.forcetorque(beam_sweep, T_sweep, 'position', x_ott_comp);
            Fotty_comp{i} = F0 * ott.forcetorque(beam_sweep, T_sweep, 'position', y_ott_comp);

            % Trap depths (compensated)
            mid_idx = ceil(length(range_ott)/2);
            win = 10;
            idxRange = max(1, mid_idx-win) : min(numel(Fottx_comp{i}(1,:)), mid_idx+win);
            Fx_comp_i = Fottx_comp{i}(1, idxRange);
            x_cross   = find(diff(sign(Fx_comp_i)) < 0);

            if ~isempty(x_cross)
                [Tx_c, Ty_c, Tz_c] = trap_depth(params, ...
                    Fottx_comp{i}(1,:), Fotty_comp{i}(2,:), Fz_comp_i, range_ott);
                depths_comp{i} = [Tx_c, Ty_c, Tz_c];
            else
                depths_comp{i} = [0, 0, 0];
            end

            % Uncompensated x/y (re-use cached Ftotx/y which were at
            % zero-bias z_eq — good enough for uncompensated stiffness)
            Ftotx{i} = Fottx_comp_raw{i};   % from zero-bias run
        end
        close(h_wait2)

        % ── From here onward: identical analysis as before ────────────

        depth_matrix      = cell2mat(depths_raw(:));
        depth_matrix      = reshape(depth_matrix, [], 3);
        depth_matrix_comp = cell2mat(depths_comp(:));
        depth_matrix_comp = reshape(depth_matrix_comp, [], 3);   

        %% Compare normalized OTT and COMSOL forces side by side
        % Figure 100: Full normalized force curves
        % Figure 101: Zoomed-in normalized force curves
        
        
        folder = uigetdir(pwd, 'Select folder containing COMSOL force files');
        if isequal(folder, 0)
            error('No folder selected.');
        end
        
        files = dir(folder);
        allData = [];
        
        for k = 1:numel(files)
            if files(k).isdir
                continue;
            end
        
            fid = fopen(fullfile(folder, files(k).name), 'r');
            if fid == -1
                continue;
            end
        
            while true
                line = fgetl(fid);
                if ~ischar(line)
                    break;
                end
        
                line = strtrim(line);
                if isempty(line) || startsWith(line, '%')
                    continue;
                end
        
                values = sscanf(line, '%f');
                if numel(values) >= 4
                    allData = [allData; values(1:4).']; %#ok<AGROW>
                end
            end
            fclose(fid);
        end
        
        if isempty(allData)
            error('No COMSOL data found.');
        end
        
        
        Rp     = allData(:,1);   % Radius (nm)
        z0     = allData(:,2);   % Position (um)
        lambda = allData(:,3);   % Wavelength (um)
        Fz     = allData(:,4);   % Force (N)
        
        % All radii present in COMSOL
        radii = unique(Rp);
        
        disp('COMSOL radii (nm):');
        disp(radii.');
        
        
        % Same color for each radius in both methods
        colors = [linspace(0,1,numel(radii))', ...
                  zeros(numel(radii),1), ...
                  linspace(1,0,numel(radii))'];
        
        % Zoom range in micrometres
        zZoom = [-0.5, 0.5];  % Adjust as needed
        
        
        nOTT = numel(R_particle);
        OTT = struct('z', cell(nOTT,1), ...
                     'Fnorm', cell(nOTT,1), ...
                     'radiusIndex', cell(nOTT,1));
        
        for i = 1:nOTT
            Rnm = R_particle(i)*1e9;
        
            % Match OTT radius to nearest COMSOL radius
            [~,ir] = min(abs(radii-Rnm));
        
            zPlot = z(:)*1e6;
            FPlot = Ftotz_raw{i}(3,:).';
        
            % Normalize by maximum absolute force
            Fscale = max(abs(FPlot), [], 'omitnan');
        
            if isempty(Fscale) || ~isfinite(Fscale) || Fscale == 0
                warning('Skipping OTT curve for R = %.1f nm: invalid force scale.', Rnm);
                OTT(i).z = [];
                OTT(i).Fnorm = [];
                continue;
            end
        
            OTT(i).z = zPlot;
            OTT(i).Fnorm = FPlot/Fscale;
            OTT(i).radiusIndex = ir;
        end
        
        
        COMSOL = struct('z', cell(numel(radii),1), ...
                        'Fnorm', cell(numel(radii),1));
        
        for i = 1:numel(radii)
            idx = abs(Rp-radii(i)) < 1e-6;
        
            zPlot = z0(idx);
            FPlot = Fz(idx);
        
            [zPlot,order] = sort(zPlot);
            FPlot = FPlot(order);
        
            % Normalize by maximum absolute force
            Fscale = max(abs(FPlot), [], 'omitnan');
        
            if isempty(Fscale) || ~isfinite(Fscale) || Fscale == 0
                warning('Skipping COMSOL curve for R = %.1f nm: invalid force scale.', radii(i));
                COMSOL(i).z = [];
                COMSOL(i).Fnorm = [];
                continue;
            end
        
            COMSOL(i).z = zPlot;
            COMSOL(i).Fnorm = FPlot/Fscale;
        end
        %%
        % Plot full normalized force comparison
        figure(100);
        clf;
        set(gcf,'Color','w');
        
        tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
        
        % -------- OTT --------
        ax1 = nexttile;
        hold(ax1,'on');
        box(ax1,'on');
        
        for i = 1:nOTT
            if isempty(OTT(i).z)
                continue;
            end
        
            ir = OTT(i).radiusIndex;
        
            plot(ax1,OTT(i).z,OTT(i).Fnorm, ...
                'Color',colors(ir,:), ...
                'LineWidth',2);
        end
        
        yline(ax1,0,'k:','HandleVisibility','off');
        
        xlabel(ax1,'$z$ ($\mu$m)','Interpreter','latex');
        ylabel(ax1,'$F_z/\max|F_z|$','Interpreter','latex');
        title(ax1,'OTT');
        set(ax1,'FontSize',14);
        grid(ax1,'on');
        ylim(ax1,[-1.05 1.05]);
        
        % -------- COMSOL --------
        ax2 = nexttile;
        hold(ax2,'on');
        box(ax2,'on');
        
        for i = 1:numel(radii)
            if isempty(COMSOL(i).z)
                continue;
            end
        
            plot(ax2,COMSOL(i).z,COMSOL(i).Fnorm, ...
                'Color',colors(i,:), ...
                'LineWidth',2, ...
                'DisplayName',sprintf('R = %.0f nm',radii(i)));
        end
        
        yline(ax2,0,'k:','HandleVisibility','off');
        
        xlabel(ax2,'$z$ ($\mu$m)','Interpreter','latex');
        ylabel(ax2,'$F_z/\max|F_z|$','Interpreter','latex');
        title(ax2,'COMSOL');
        set(ax2,'FontSize',14);
        grid(ax2,'on');
        ylim(ax2,[-1.05 1.05]);
        
        legend(ax2,'Location','best');
        
        sgtitle('Normalized axial force comparison: OTT vs COMSOL');
        
        % Plot zoomed-in normalized force comparison
        figure(101);
        clf;
        set(gcf,'Color','w');
        
        tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
        
        % -------- OTT: zoom --------
        ax1z = nexttile;
        hold(ax1z,'on');
        box(ax1z,'on');
        
        for i = 1:nOTT
            if isempty(OTT(i).z)
                continue;
            end
        
            ir = OTT(i).radiusIndex;
        
            plot(ax1z,OTT(i).z,OTT(i).Fnorm, ...
                'Color',colors(ir,:), ...
                'LineWidth',2);
        end
        
        yline(ax1z,0,'k:','HandleVisibility','off');
        
        xlim(ax1z,zZoom);
        ylim(ax1z,[-1.05 1.05]);
        
        xlabel(ax1z,'$z$ ($\mu$m)','Interpreter','latex');
        ylabel(ax1z,'$F_z/\max|F_z|$','Interpreter','latex');
        title(ax1z,'OTT (zoomed)');
        set(ax1z,'FontSize',14);
        grid(ax1z,'on');
        
        % -------- COMSOL: zoom --------
        ax2z = nexttile;
        hold(ax2z,'on');
        box(ax2z,'on');
        
        for i = 1:numel(radii)
            if isempty(COMSOL(i).z)
                continue;
            end
        
            plot(ax2z,COMSOL(i).z,COMSOL(i).Fnorm, ...
                'Color',colors(i,:), ...
                'LineWidth',2, ...
                'DisplayName',sprintf('R = %.0f nm',radii(i)));
        end
        
        yline(ax2z,0,'k:','HandleVisibility','off');
        
        xlim(ax2z,zZoom);
        ylim(ax2z,[-1.05 1.05]);
        
        xlabel(ax2z,'$z$ ($\mu$m)','Interpreter','latex');
        ylabel(ax2z,'$F_z/\max|F_z|$','Interpreter','latex');
        title(ax2z,'COMSOL (zoomed)');
        set(ax2z,'FontSize',14);
        grid(ax2z,'on');
        
        legend(ax2z,'Location','best');
        
        sgtitle('Zoomed normalized axial force comparison: OTT vs COMSOL');

%%
        % %PLOT X
        % figure (5609)
        % hold on 
        % 
        % 
        % for i=1:length(R_particle)
        %     col=i/length(R_particle);
        %     plot(z/params.wl_0,Ftotx{i}(1,:)/max(abs(Ftotx{i}(1,:))),'color',[col 0 1-col],'linewidth',2); 
        % end 
        % xlabel('Distance x/\lambda_0')
        % ylabel('Force Fx, N')
        % hold off
        % set(gca,'Fontsize',15)
        % title('OTT x force')
        % 
        %PLOT Y
        % figure (65757)
        % hold on 
        % for i=1:length(R_particle)
        %     col=i/length(R_particle);
        %     plot(z/params.wl_0,Ftoty{i}(2,:)/max(abs(Ftoty{i}(2,:))),'color',[col 0 1-col],'linewidth',2); 
        % end 
        % xlabel('Distance y/\lambda_0')
        % ylabel('Force Fy, N')
        % hold off
        % set(gca,'Fontsize',15)
        % title('OTT y force')
        
        %% kappa calculation
        kapz(1:length(R_particle))=0; 
        kapx =kapz;
        kapy=kapz;
        zeqx = kapz;
        zeqy = kapz;
        zeqz = kapz;
        comp_eqx = kapz;
        comp_eqy = kapz;
        comp_eqz = kapz;
        comp_kapx = kapy;
        comp_kapy = kapy;
        comp_kapz = kapz;
        abs_SPH_ED = zeros(length(R_particle), 4);
        abs_SPH_MD = abs_SPH_ED;
        abs_SPH_MQ = abs_SPH_ED;
        abs_SPH_EQ = abs_SPH_ED;
        kapx_signed = nan(size(R_particle));
        kapy_signed = nan(size(R_particle));
        kapz_signed = nan(size(R_particle));
        for i=1:length(R_particle)
            
            z_ind_F0_neg_comp = find(diff(sign(Fottz_comp{i}(3,:))) < 0)
            % Find zero-crossings for each axis independently
            z_ind_F0_neg = find(diff(sign(Ftotz{i}(3,:))) < 0) % Z: positive to negative force
            %for x and y find only crossing close to zero
            mid_idx = ceil(length(z)/2);
            win = 10;             % search windo
            N = numel(Ftotx{i}(1,:));
            idxRange = max(1, mid_idx-win) : min(N, mid_idx+win);
            
            % X force: look only near the center
            Fx = Ftotx{i}(1,idxRange);
            x_ind_local = find(diff(sign(Fx)) < 0); % positive -> negative
            x_ind_F0_neg = idxRange(x_ind_local); % global indices
    
            % X force compensated 
            Fx_comp = Fottx_comp{i}(1,idxRange);
            x_ind_local_comp = find(diff(sign(Fx_comp)) < 0); % positive -> negative
            x_ind_F0_neg_comp = idxRange(x_ind_local_comp); % global indices
            
    
            % Y force
            Fy = Ftoty{i}(2,idxRange);
            y_ind_local = find(diff(sign(Fy)) < 0);   % positive -> negative
            y_ind_F0_neg = idxRange(y_ind_local);     % global indices

            nFit = 5;   % points on each side used for linear fit
            

        
       
        
            [~, ix0] = min(abs(z));   % x closest to zero
            idx = max(1,ix0-nFit):min(length(z),ix0+nFit);
        
            p = polyfit(z(idx), Ftotx{i}(1,idx), 1);
            kapx_signed(i) = -p(1);
        
        
            [~, iy0] = min(abs(z));
            idx = max(1,iy0-nFit):min(length(z),iy0+nFit);
        
            p = polyfit(z(idx), Ftoty{i}(2,idx), 1);
            kapy_signed(i) = -p(1);
        
        
            [~, iz0] = min(abs(z - zeqz(i)));
            idx = max(1,iz0-nFit):min(length(z),iz0+nFit);
        
            p = polyfit(z(idx), Ftotz{i}(3,idx), 1);
            kapz_signed(i) = -p(1);
        
            %--- Z direction compensated
            if ~isempty(z_ind_F0_neg_comp)
                if length(z_ind_F0_neg_comp) > 1
                    disp("Z: More than one comp zero-crossing, picking closest to mid")
                    [~, closestIndexZcomp] = min(abs(z_ind_F0_neg_comp - mid_idx));
                else
                    disp("Z: One compzero-crossing found")
                    closestIndexZcomp = 1;
                end
                ind_F0z_comp = z_ind_F0_neg_comp(closestIndexZcomp);
                % Compensated Z
                comp_eqz(i)  = z(ind_F0z_comp);
                F2_comp = Fottz_comp{i}(3, ind_F0z_comp);
                F1_comp = Fottz_comp{i}(3, ind_F0z_comp-1);
                comp_kapz(i) = -(F2_comp-F1_comp) / (z(ind_F0z_comp) - z(ind_F0z_comp-1))
        
        
                %% Scattering cross-sections (Z equilibrium)
                CS_ED_comp = Cs_scEDfull{i};
                CS_MD_comp = Cs_scMDfull{i};
                CS_EQ_comp = Cs_scEQfull{i};
                CS_MQ_comp = Cs_scMQfull{i};
        
                csedvec_comp = CS_ED_comp(1, :);
                csmdvec_comp = CS_MD_comp(1, :);
                cseqvec_comp = CS_EQ_comp(1, :);
                csmqvec_comp = CS_MQ_comp(1, :);
        
                % Compensated scattering
                CS_SPH_ED_comp(i) = csedvec_comp(ind_F0z_comp);
                CS_SPH_MD_comp(i) = csmdvec_comp(ind_F0z_comp);
                CS_SPH_EQ_comp(i) = cseqvec_comp(ind_F0z_comp);
                CS_SPH_MQ_comp(i) = csmqvec_comp(ind_F0z_comp);
        
        
            else
                disp("Z: No comp zero-crossing found, kap=0")
                comp_eqz(i)  = 0;
                comp_kapz(i) = 0;
        
                % Scattering cross-sections fall back to mid_idx
                CS_ED_comp = Cs_scEDfull{i};
                CS_MD_comp = Cs_scMDfull{i};
                CS_EQ_comp = Cs_scEQfull{i};
                CS_MQ_comp = Cs_scMQfull{i};
        
                csedvec_comp = CS_ED_comp(1, :);
                csmdvec_comp = CS_MD_comp(1, :);
                cseqvec_comp = CS_EQ_comp(1, :);
                csmqvec_comp = CS_MQ_comp(1, :);
        
                CS_SPH_ED_comp(i) = csedvec_comp(mid_idx);
                CS_SPH_MD_comp(i) = csmdvec_comp(mid_idx);
                CS_SPH_EQ_comp(i) = cseqvec_comp(mid_idx);
                CS_SPH_MQ_comp(i) = csmqvec_comp(mid_idx);
        
            end
    
                %% --- X direction compesnated ---
            if ~isempty(x_ind_F0_neg_comp)
                if length(x_ind_F0_neg_comp) > 1
                    disp("X: More than one zero-crossing, picking closest to mid")
                    [~, closestIndex] = min(abs(x_ind_F0_neg_comp - mid_idx));
                else
                    disp("X: One zero-crossing found")
                    closestIndex = 1;
                end
                ind_F0x_comp = x_ind_F0_neg_comp(closestIndex);
        
                F2 = Fottx_comp{i}(1, ind_F0x_comp);
                F1 = Fottx_comp{i}(1, ind_F0x_comp-1);
                comp_kapx(i) = -(F2-F1) / (z(ind_F0x_comp) - z(ind_F0x_comp-1));
                comp_eqx(i) = (z(ind_F0x_comp) + z(ind_F0x_comp-1)) / 2;
        
            else
                disp("X: No zero-crossing found, kap=0")
                comp_eqx(i)  = z(mid_idx);
                comp_kapx(i) = 0;
            end
        
        
            %--- Z direction ---
            if ~isempty(z_ind_F0_neg)
                if length(z_ind_F0_neg) > 1
                    disp("Z: More than one zero-crossing, picking closest to mid")
                    [~, closestIndexZ] = min(abs(z_ind_F0_neg - mid_idx));
                else
                    disp("Z: One zero-crossing found")
                    closestIndexZ = 1;
                end
                ind_F0z = z_ind_F0_neg(closestIndexZ);
        
                F2 = Ftotz{i}(3, ind_F0z);
                F1 = Ftotz{i}(3, ind_F0z-1);
                kapz(i)  = -(F2-F1) / (z(ind_F0z) - z(ind_F0z-1));
                zeqz(i)  = (z(ind_F0z) + z(ind_F0z-1)) / 2;
                (z(ind_F0z));
        
        
                %% Scattering cross-sections (Z equilibrium)
                CS_ED = Cs_scEDfull{i};
                CS_MD = Cs_scMDfull{i};
                CS_EQ = Cs_scEQfull{i};
                CS_MQ = Cs_scMQfull{i};
        
                csedvec = CS_ED(1, :);
                csmdvec = CS_MD(1, :);
                cseqvec = CS_EQ(1, :);
                csmqvec = CS_MQ(1, :);
        
                CS_SPH_ED(i) = csedvec(ind_F0z);
                CS_SPH_MD(i) = csmdvec(ind_F0z);
                CS_SPH_EQ(i) = cseqvec(ind_F0z);
                CS_SPH_MQ(i) = csmqvec(ind_F0z);
        
    
                %% Absorption cross-sections (Z equilibrium)
                A_ED = Cs_abs_ED{i};
                A_MD = Cs_abs_MD{i};
                A_EQ = Cs_abs_EQ{i};
                A_MQ = Cs_abs_MQ{i};
                for r = 1:4
                    abs_SPH_ED(i, r) = A_ED(r, ind_F0z);
                    abs_SPH_MD(i, r) = A_MD(r, ind_F0z);
                    abs_SPH_MQ(i, r) = A_MQ(r, ind_F0z);
                    abs_SPH_EQ(i, r) = A_EQ(r, ind_F0z);
                end
        
            else
                disp("Z: No zero-crossing found, kap=0")
                kapz(i) = 0;
                zeqz(i) = 0;
        
        
                % Scattering cross-sections fall back to mid_idx
                CS_ED = Cs_scEDfull{i};
                CS_MD = Cs_scMDfull{i};
                CS_EQ = Cs_scEQfull{i};
                CS_MQ = Cs_scMQfull{i};
        
                csedvec = CS_ED(1, :);
                csmdvec = CS_MD(1, :);
                cseqvec = CS_EQ(1, :);
                csmqvec = CS_MQ(1, :);
        
                CS_SPH_ED(i) = csedvec(mid_idx);
                CS_SPH_MD(i) = csmdvec(mid_idx);
                CS_SPH_EQ(i) = cseqvec(mid_idx);
                CS_SPH_MQ(i) = csmqvec(mid_idx);
        
        
                A_ED = Cs_abs_ED{i};
                A_MD = Cs_abs_MD{i};
                A_EQ = Cs_abs_EQ{i};
                A_MQ = Cs_abs_MQ{i};
                for r = 1:4
                    abs_SPH_ED(i, r) = A_ED(r, mid_idx);
                    abs_SPH_MD(i, r) = A_MD(r, mid_idx);
                    abs_SPH_MQ(i, r) = A_MQ(r, mid_idx);
                    abs_SPH_EQ(i, r) = A_EQ(r, mid_idx);
                end
            end
        
            %% --- X direction (stiffness only) ---
            if ~isempty(x_ind_F0_neg)
                if length(x_ind_F0_neg) > 1
                    disp("X: More than one zero-crossing, picking closest to mid")
                    [~, closestIndex] = min(abs(x_ind_F0_neg - mid_idx));
                else
                    disp("X: One zero-crossing found")
                    closestIndex = 1;
                end
                ind_F0x = x_ind_F0_neg(closestIndex);
        
                F2 = Ftotx{i}(1, ind_F0x);
                F1 = Ftotx{i}(1, ind_F0x-1);
                kapx(i) = -(F2-F1) / (z(ind_F0x) - z(ind_F0x-1));
                zeqx(i) = (z(ind_F0x) + z(ind_F0x-1)) / 2;
       
        
            else
                disp("X: No zero-crossing found, kap=0")
                kapx(i) = 0;
                zeqx(i) = 0;
    
            end
        
            %% --- Y direction (stiffness only) ---
            if ~isempty(y_ind_F0_neg)
                if length(y_ind_F0_neg) > 1
                    disp("Y: More than one zero-crossing, picking closest to mid")
                    [~, closestIndex] = min(abs(y_ind_F0_neg - mid_idx));
                else
                    disp("Y: One zero-crossing found")
                    closestIndex = 1;
                end
                ind_F0y = y_ind_F0_neg(closestIndex);
        
                F2 = Ftoty{i}(2, ind_F0y);
                F1 = Ftoty{i}(2, ind_F0y-1);
                kapy(i) = -(F2-F1) / (z(ind_F0y) - z(ind_F0y-1));
                zeqy(i) = (z(ind_F0y) + z(ind_F0y-1)) / 2;
        
            else
                disp("Y: No zero-crossing found, kap=0")
                kapy(i) = 0;
                zeqy(i) = 0;
    
            end
        
        end 
        %{
        %% Computing incoming Intensity
        beam.basis ='regular';
        z_plane =0; %put integration plane at 0 becuase that is where the focus lies
        nx = 100;  % Grid resolution
        xrange = linspace(-10, 10, nx) * wl_0;  
        yrange = linspace(-10, 10, nx) * wl_0;
        [X, Y] = meshgrid(xrange, yrange);
        Z = z_plane * ones(size(X));  % Constant z-plane at 0
        
        % Flatten grid for field evaluation
        xyz_plane = [X(:), Y(:), Z(:)].';  % 3 x N matrix
        
        % Compute the fields on the plane
        [E_plane, H_plane] = beam.emFieldXyz(xyz_plane);
        
        % Compute Poynting vector: note the division by 376 to account for the impedance of free space.
        cross_EH = cross(E_plane, conj(H_plane/376), 1);  
        Sz = real(cross_EH(3, :));  % z-component gives the intensity direction
        
        % Define the differential area element on the plane
        dx = xrange(2) - xrange(1);
        dy = yrange(2) - yrange(1);
        dA = dx * dy;
        
        %{
        %THIS APPROACH GIVES A DIFFERENT RESULT, MAYBE UNITS?
        xyz = [X(:) Y(:) zeros(size(X(:)))].';
        
        % Calculate the E and H near-fields
        % For this we need to use the regular VSWF basis (finite at origin)
        % For a scattering particle, we could also choose to visulise the
        % scattered field or the total field
        [E, H] = ibeam.emFieldXyz(xyz);
        
        % Calculate the intensity of the E field
        Ii=reshape(sqrt(sum(real(E).^2,1)),[nx,ny]);
        P_total = sum(Ii(:)) * dA;
        %}
        
        % Reshape the intensity into the 2D grid 
        I_z = 0.5 * reshape(Sz, size(X));  % Intensity distribution I(x,y) in god knows which units 
        
        ix = round(nx/2);
        iy = round(nx/2);
        I_inc = I_z(ix, iy);  % local incident intensity
        
        P_total = sum(I_z(:)) * dA;
        disp(['Total beam power: ', num2str(P_total/2e-17), ' W']);
        beam.power
        %}
        %% Computing frequency and recoil rate 
        M=4/3*pi*R_particle.^3*params.Dens; % particle mass
        
        %ext_tot = ext_SPH_ED+ext_SPH_MD;
        CS_SPH_tot_comp = CS_SPH_ED_comp + CS_SPH_MD_comp+CS_SPH_EQ_comp+CS_SPH_MQ_comp;
        CS_tot=CS_ED+CS_MD+CS_EQ+CS_MQ; % Total cross-section
        CS_SPH_tot = CS_SPH_ED + CS_SPH_MD+CS_SPH_EQ+CS_SPH_MQ;
        abs_tot = abs_SPH_MD +abs_SPH_ED+abs_SPH_EQ+abs_SPH_MQ;
        
        %beam.power = 20
        beam.power = 1e16; 
        beam.power/(2* params.Z *(params.n_medium*k)^2)
        Psc=CS_tot.*beam.power/ (2* params.Z *(params.n_medium*k)^2);
        Pscsph=CS_SPH_tot.*beam.power/ (2* params.Z *(params.n_medium*k)^2); % Scattered power 
        Pabs = abs_tot.*beam.power/ (2* params.Z *(params.n_medium*k)^2)' ;% absorbed power 
        Pscsph_comp=CS_SPH_tot_comp.*beam.power/ (2* params.Z *(params.n_medium*k)^2); % Scattered power compensated
        
        %%
        
        Omegaz=sqrt(kapz./M);
        Omegax=sqrt(kapx./M);
        Omegay=sqrt(kapy./M);
        
        %%
        computeGamma = @(Omega) ...
            (0.2 * Pscsph .* (k * params.c ./ Omega)) ./ (M * params.c^2);
        
        Gammasphx = computeGamma(Omegax);  Gammasphx(isinf(Gammasphx)) = 0;
        Gammasphy = computeGamma(Omegay);  Gammasphy(isinf(Gammasphy)) = 0;
        Gammasphz = computeGamma(Omegaz);  Gammasphz(isinf(Gammasphz)) = 0;
  
        
        %%
        %compensated 
        Omegaz_comp=sqrt(comp_kapz./M);
        Omegax_comp=sqrt(real(comp_kapx)./M);
        %Omegay_comp=sqrt(real(comp_kapy)./M);
        
        
        computeGamma_comp= @(Omega) ...
            (0.2 * Pscsph_comp .* (k * params.c ./ Omega)) ./ (M * params.c^2);
        
        
        Gammasphx_comp = computeGamma_comp(Omegax_comp);  Gammasphx_comp(isinf(Gammasphx_comp)) = 0;
        %Gammasphy_comp = computeGamma_comp(Omegay_comp);  Gammasphy_comp(isinf(Gammasphy_comp)) = 0;
        Gammasphz_comp = computeGamma_comp(Omegaz_comp);  Gammasphz_comp(isinf(Gammasphz_comp)) = 0;
        % %% polarizability vs radius plots for plane wave illumination 
        % 
        % for i = 1:length(R_particle)
        %     al_ed = inc_EDfull{i};
        %     al_eq = inc_EQfull{i};
        %     al_md = inc_MDfull{i};
        %     al_mq = inc_MQfull{i};
        % 
        %     inc_ed(i) = al_ed(1,251);
        %     inc_eq(i) = al_ed(1,251);
        %     inc_md(i) = al_ed(1,251);
        %     inc_mq(i) = al_ed(1,251);
        % end
        % figure(233)
        % hold on 
        % plot(R_particle,real(inc_ed),'b',LineWidth=2)
        % plot(R_particle,real(inc_eq),'b--',LineWidth=2)
        % plot(R_particle,real(inc_md),'r',LineWidth=2)
        % plot(R_particle,real(inc_mq),'r--',LineWidth=2)
        % hold off
        % legend('ed','eq','md','mq')
        % xlabel('particle radius')
        % ylabel('multipole')
        % title('plane wave illumination')
        % %%
        % %plot polarizaibilites
        % alpha_ed= zeros(length(R_particle),1);
        % alpha_eq= alpha_ed;
        % alpha_md =alpha_ed;
        % alpha_mq =alpha_ed;
        % pre_md = 1i*6*pi/(k^3);%*params.mu_0
        % pre_eq = 1i*40*pi/(k^5);%*params.eps_0
        % pre_ed = 1i*6*pi/(k^3); %params.eps_0*
        % pre_mq = 1i*40*pi/(k^5);%*params.mu_0
        % for i = 1:length(R_particle)
        %     %extract a_i and b_i coefficients for each particles and save them in
        %     %an array
        %     ai = a_at_1550{i};
        %     bi = b_at_1550{i};
        %     alpha_ed(i) = ai{1};
        %     alpha_eq(i) = ai{2};
        %     alpha_md(i) = bi{1};
        %     alpha_mq(i) = bi{2};
        % end
        % %alpha_ed = pre_ed.*alpha_ed;
        % %alpha_md = pre_md.*alpha_md;
        % %alpha_eq = pre_eq.*alpha_eq;
        % %alpha_mq = pre_mq.*alpha_mq;
        % figure(232)
        % hold on 
        % plot(R_particle,real(1i*alpha_ed),'b',LineWidth=2)
        % plot(R_particle,real(1i*alpha_eq),'b--',LineWidth=2)
        % plot(R_particle,real(1i*alpha_md),'r',LineWidth=2)
        % plot(R_particle,real(1i*alpha_mq),'r--',LineWidth=2)
        % hold off
        % legend('ed','eq','md','mq')
        % xlabel('particle radius')
        % ylabel('multipole')
        % title('plane wave illumination')
        %% Plots
        figure;
        tiledlayout(3,1,'TileSpacing','compact','Padding','compact')
        
        nexttile
        plot(R_particle*1e9, kapx_signed, 'LineWidth', 2)
        yline(0,'k--')
        ylabel('\kappa_x (N/m)')
        title('Signed trap stiffness')
        
        nexttile
        plot(R_particle*1e9, kapy_signed, 'LineWidth', 2)
        yline(0,'k--')
        ylabel('\kappa_y (N/m)')
        
        nexttile
        plot(R_particle*1e9, kapz_signed, 'LineWidth', 2)
        yline(0,'k--')
        ylabel('\kappa_z (N/m)')
        xlabel('Particle radius (nm)')
        
        set(findall(gcf,'Type','axes'),'FontSize',16)
        
        %cool plot 
        startColor = [150, 30, 30]/255;    %  small I
        %{
        radius_threshold = 280e-9; % 280 nm in meters
        
        % Find indices where R_particle exceeds the threshold
        indices = R_particle > radius_threshold;
        
        % Filter data based on the threshold condition
        R_particle = R_particle(indices);
        zeqz = zeqz(indices);
        Omegaz = Omegaz(indices);
        Omegax = Omegax(indices);
        CS_SPH_MQ = CS_SPH_MQ(indices);
        CS_SPH_ED = CS_SPH_ED(indices);
        CS_SPH_EQ = CS_SPH_EQ(indices);
        %}
        
        figure(1)
        
        % Create subplot 1
        subplot(4, 1, 1)
        hold on 
        plot(R_particle * 1e9, zeqz/params.wl_0, 'Color', startColor, 'LineWidth', 4)
        plot(R_particle * 1e9, zeqx/params.wl_0, 'LineWidth', 4)
        plot(R_particle * 1e9, zeqy/params.wl_0, 'LineWidth', 4)
        hold off
         ylabel('z_{eq}/\lambda_0')
        set(gca, 'FontSize', 20)
        box on
        
        % Hide x-axis tick labels for the first subplot
        set(gca, 'XTickLabel', [])
        
        % Create subplot 2
        subplot(4, 1, 2)
        hold on 
        plot(R_particle * 1e9, Omegaz / (2 * pi) * 1e-3, 'Color', startColor, 'LineWidth', 4)
        plot(R_particle * 1e9, Omegax / (2 * pi) * 1e-3, 'Color', [88, 151, 244] / 255, 'LineWidth', 3)
        hold off
        ylabel('\Omega (kHz)')
        legend('z freq', 'x freq')
        set(gca, 'FontSize', 20)
        box on
        
        % Hide x-axis tick labels for the second subplot
        set(gca, 'XTickLabel', [])
        
        %Create subplot 3
        subplot(4, 1, 3)
        hold on
        plot(R_particle * 1e9, CS_SPH_MD, 'Color', startColor, 'LineWidth', 4)
        plot(R_particle * 1e9, CS_SPH_ED, 'Color', [88, 151, 244] / 255, 'LineWidth', 4)
        plot(R_particle * 1e9, CS_SPH_EQ, 'LineStyle', '--', 'Color', [88, 151, 244] / 255, 'LineWidth', 4)
        plot(R_particle * 1e9, CS_SPH_MQ, 'LineStyle', '--', 'Color', startColor, 'LineWidth', 4)
        hold off
        legend('MD', 'ED', 'EQ', 'MQ')
        ylabel('Q_{scatt}')
        %set(gca, 'YScale', 'log')
        set(gca, 'FontSize', 20)
        box on
        set(gca, 'XTickLabel', [])
        
        
        subplot(4, 1, 4)
        hold on
        plot(R_particle*1e9, depth_matrix(:,1), 'Color',  [31, 73, 135] / 255 , 'LineWidth', 4); % X
        plot(R_particle*1e9, depth_matrix(:,2), 'Color', [88, 151, 244] / 255, 'LineWidth', 4); % Y
        plot(R_particle*1e9, depth_matrix(:,3),  'Color', startColor, 'LineWidth', 4); % Z
        hold off
        legend('trap depth x', 'trap depth y', 'trap depth z')
        ylabel('Trap depth (k_B T)');
        set(gca, 'FontSize', 20)
        
        box on
        
        xlabel('Particle radius (nm)')
        %% Plot compenstaed
        
        
        %cool plot 
        startColor = [150, 30, 30]/255;    %  small I
        
        figure(2)
        
        % Create subplot 1
        subplot(4, 1, 1)
        plot(R_particle * 1e9, comp_eqz/params.wl_0, 'Color', startColor, 'LineWidth', 4)
         ylabel('z_{eq}_{comp}/\lambda_0')
        set(gca, 'FontSize', 20)
        box on
        
        % Hide x-axis tick labels for the first subplot
        set(gca, 'XTickLabel', [])
        
        % Create subplot 2
        subplot(4, 1, 2)
        hold on 
        plot(R_particle * 1e9, Omegaz_comp / (2 * pi) * 1e-3, 'Color', startColor, 'LineWidth', 4)
        plot(R_particle * 1e9, Omegax_comp / (2 * pi) * 1e-3, 'Color', [88, 151, 244] / 255, 'LineWidth', 3)
        hold off
        ylabel('\Omega_{comp} (kHz)')
        legend('z freq', 'x freq')
        set(gca, 'FontSize', 20)
        box on
        
        % Hide x-axis tick labels for the second subplot
        set(gca, 'XTickLabel', [])
        
        %Create subplot 3
        subplot(4, 1, 3)
        hold on
        plot(R_particle * 1e9, CS_SPH_MD_comp, 'Color', startColor, 'LineWidth', 4)
        plot(R_particle * 1e9, CS_SPH_ED_comp, 'Color', [88, 151, 244] / 255, 'LineWidth', 4)
        plot(R_particle * 1e9, CS_SPH_EQ_comp, 'LineStyle', '--', 'Color', [88, 151, 244] / 255, 'LineWidth', 4)
        plot(R_particle * 1e9, CS_SPH_MQ_comp, 'LineStyle', '--', 'Color', startColor, 'LineWidth', 4)
        hold off
        legend('MD', 'ED', 'EQ', 'MQ')
        ylabel('Q_{scatt,comp}')
        %set(gca, 'YScale', 'log')
        set(gca, 'FontSize', 20)
        box on
        set(gca, 'XTickLabel', [])
        
        
        subplot(4, 1, 4)
        hold on
        plot(R_particle*1e9, depth_matrix_comp(:,1), 'Color',  [31, 73, 135] / 255 , 'LineWidth', 4); % X
        plot(R_particle*1e9, depth_matrix_comp(:,2), 'Color', [88, 151, 244] / 255, 'LineWidth', 4); % Y
        plot(R_particle*1e9, depth_matrix_comp(:,3),  'Color', startColor, 'LineWidth', 4); % Z
        hold off
        legend(' x', ' y', ' z')
        ylabel('Trap depth_{comp} (k_B T)');
        set(gca, 'FontSize', 20)
        
        box on
        
        xlabel('Particle radius (nm)')
    
    
    
    
    
    
    
        % figure(334)
        % hold on 
        % title('Total absorption and scattering efficiency (no prefactor)')
        % plot(R_particle*1e9, abs_tot,'linewidth',4)
        % plot(R_particle*1e9, CS_SPH_tot ,'linewidth',4)
        % xlabel('Particle radius (nm)')
        % ylabel('unitless')
        % legend('absorption', 'scattering')
        % set(gca,'fontsize',20) 
        % 
        % figure(23423)
        % hold on
        
        % % --- MAIN PLOTS ---
        % plot(R_particle * 1e9, CS_SPH_MD, 'Color', startColor, 'LineWidth', 3)
        % plot(R_particle * 1e9, CS_SPH_ED, 'Color', [88,151,244]/255, 'LineWidth', 3)
        %  plot(R_particle * 1e9, CS_SPH_EQ, '--', 'Color', 'r', 'LineWidth', 3)
        %  plot(R_particle * 1e9, CS_SPH_MQ, '--', 'Color', 'b', 'LineWidth', 3)
        % 
        % legend({'MD','ED','EQ','MQ'})
        % 
        % % --- FORMATTING ---
        % 
        % set(gca, 'FontSize', 20)
        % box on
        %%
        
        % 
        % %plot recoil freq rate
        % figure(17)
        % hold on
        % title('Recoil to Frequency rate \Gamma/\Omega for different particle Radii ')
        % plot(R_particle*1e9, Gammasphz./Omegaz,'linewidth',4)
        % plot(R_particle*1e9, Gammasphz_comp./Omegaz_comp,'linewidth',4)
        % %plot(R_particle*1e9, Gammasphx./Omegax,'linewidth',4) 
        % hold off
        % xlabel('Particle radius, nm')
        % ylabel('\Gamma/\Omega')
        % legend('\Gamma_z/\Omega_z', '\Gamma_z/\Omega_z  COMPENSATED')
        % set(gca,'fontsize',15) 
        % 
        % damping_ratio = Gammasphz ./ Omegaz;
        % save('damping_ratio.mat', 'damping_ratio');
        
        % To reload later:
        % load('damping_ratio.mat')
        
        % figure(18)
        % plot(R_particle * 1e9, Ftotz_raw(3,:),'linewidth',3) 
        % xlabel('Particle radius, nm')
        % ylabel('force z')
        % set(gca,'fontsize',15) 
        % box on 
        %% Calculate gamma/omega for bright trap 
        % clear variables
        % rho = 1850;
        % mass=8.3e-16;
        % radius = 298e-9;
        % volume = mass/rho;
        % volume = 4*pi/3*radius^3
        % mass = rho*volume
        % 
        % radius = (3*volume/(4*pi))^(1/3)
        % radius=421e-9
               %%
            n = 1.45;
            eps_r = n^2;               % dielectric permittivity
            rho = 1850;
            lambda0 = 1064e-9;         % m, wavelength
            T = 300; % K, gas temperature
            NA=0.95;
            w0 = 0.5*lambda0/NA;
            xR = pi*w0.^2 / lambda0;
            mgas = 28 * 1.66e-27;      % kg, mass of residual gas (atomic mass units -> kg)
            
            % Fundamental constants
            c = 299792458;             % m/s
            kb = 1.380649e-23;         % J/K
            hbar = 6.62607015e-34 / (2*pi);  % J*s / (2*pi)
            
            % Derived quantities
            vgas = sqrt(8 * kb * T / (pi * mgas));   % m/s, average gas thermal speed
            chi = 3 * (eps_r - 1) ./ (eps_r + 2);    % electric susceptibility (Clausius-Mossotti)
            k = 2 * pi ./ lambda0;                   % m^-1, wavenumber
            
            % Example: user must supply R (radius) and Ppascal (pressure in Pa)
             R = R_particle;         % uncomment and set as needed (m)
            
            % If you want to use the numeric Pressure value from your Mathematica code:
            Pressure = 2e-8;  % Pa (example)
            Ppascal = Pressure;                % set Ppascal from the example Pressure
            P = 0.8;                             % optical power (Mathematica used P = 1)
            
            % Volume and gas damping
            V = 4/3 * pi .* R.^3;    
            gamma_g = (64/3) .* R.^2 .* Ppascal ./ (rho .* V .* vgas);   % gas damping (1/s)
            
            % Mechanical frequency (Omega0) and scattering (recoil) rate (Gamma_sc)
            % Use elementwise ops to allow vector R
            Omega0 = sqrt( chi .* k .* P ./ (pi .* c .* rho .* xR.^3) );  % rad/s
            
            % recoil / scattering rate
            Gamma_sc = Omega0 .* chi .* k.^5 .* (4/3 * pi .* R.^3) .* xR.^2 ./ (60 * pi) ...
                       .* (2 + 5 .* (1 - 1 ./ (k .* xR)).^2);
        
        % Display results (example)
        fprintf('xR = %.3e m\n', xR);
        fprintf('k = %.3e 1/m\n', k);
        fprintf('Omega0 = %.3e rad/s\n', Omega0);
        fprintf('Gamma_sc = %.3e 1/s\n', Gamma_sc);
        fprintf('gamma_g = %.3e 1/s\n', gamma_g); 
        gamma_omega = Gamma_sc/Omega0
        %%
        gamma_omega = Gamma_sc/Omega0;
        figure(16)
        subplot(2,1,1) 
        hold on
        
        plot(R_particle*1e9,  gamma_omega,'Color', startColor,'linewidth',4)
        set(gca,'fontsize',15) 
        box on 
        
        
        subplot(2,1,2)
        hold on
        plot(R_particle*1e9, Gammasphz./Omegaz,'Color', startColor,'linewidth',4)
        plot(R_particle*1e9, Gammasphx./Omegax,'b--','linewidth',4)
        plot(R_particle*1e9, 0.17*ones(size(R_particle)), 'k--', 'LineWidth', 2)
        plot(R_particle*1e9, Gammasphz_comp./Omegaz_comp,'LineStyle', '--','Color', startColor,'linewidth',4)
        ylabel('\Gamma/\Omega')
        legend('\Gamma_z/\Omega_z','\Gamma_x/\Omega_x','ref','\Gamma_z_comp/\Omega_z_comp')
        set(gca,'fontsize',15) 
        box on 
        
        
        %%
        
        
        %{
        subplot(4,1,4)
        hold on
        %semilogy(R_particle*1e9, CS_ED,'b','linewidth',2)
        plot(R_particle*1e9, CS_MD,'r','linewidth',2)
        plot(R_particle*1e9, CS_ED,'b','linewidth',2)
        plot(R_particle*1e9, CS_EQ,'b--','linewidth',2)
        plot(R_particle*1e9, CS_MQ,'r--','linewidth',2)
        legend('MD','ED','EQ','MQ')
        xlabel('Particle radius, nm')
        ylabel('Scattering Efficiency')
        set(gca,'fontsize',15)
        box on
        %}
        
        
        % 
        % 
        % figure(13)
        % plot(R_particle*1e9, zeqz,'linewidth',3) 
        % xlabel('Particle radius, nm')
        % ylabel('Eq position along z')
        % set(gca,'fontsize',15) 
        % box on 
        
        %plot scattering coeff
        % figure(15)
        % subplot(3,1,1)
        %{
        yyaxis left
        hold on 
        plot(R_particle*1e9, kapz)
        plot(R_particle*1e9, kapx)
        ylabel('Stiffness (N/m)')
        xlabel('Radius (m)')
        title('Stiffness and Frequency vs. Radius')
        legend('z kappa, xy kappa')
        if all(kapz == 0)
            % Set a default y-limit if kap is all zeros, e.g., [0 1]
            ylim([0 1])
        else
            % Set y-limits based on actual data if kap has non-zero values
            set(gca, 'YLim', [min(kapz), max(kapz)])
        end
        
        % Plot frequency on the right y-axis without a new plot
        yyaxis right
        ylabel('Frequency (kHz)')
        if all(Omegaz == 0)
            % Set a default y-limit if kap is all zeros, e.g., [0 1]
            ylim([0 1])
        else
            % Set y-limits based on actual data if kap has non-zero values
            set(gca, 'YLim', [min(Omegaz/(2*pi)*1e-3), max(Omegaz)/(2*pi)*1e-3])  % Set YLim directly from frequency
        end
        %}
        % hold on
        % %semilogy(R_particle*1e9, CS_ED,'b','linewidth',2)
        % plot(R_particle*1e9, CS_SPH_MD+CS_SPH_ED,'r','linewidth',2)
        % plot(R_particle*1e9, abs_tot,'b','linewidth',2)
        % legend('sc','abs')
        % xlabel('Particle radius, nm')
        % ylabel('Scattering Efficiency')
        % set(gca,'fontsize',15)
        % box on
        %{
        subplot(3,1,2)
        hold on
        %semilogy(R_particle*1e9, CS_ED,'b','linewidth',2)
        plot(R_particle*1e9, CS_MD,'r','linewidth',2)
        plot(R_particle*1e9, CS_ED,'b','linewidth',2)
        plot(R_particle*1e9, CS_EQ,'b--','linewidth',2)
        plot(R_particle*1e9, CS_MQ,'r--','linewidth',2)
        legend('MD','ED','EQ','MQ')
        xlabel('Particle radius, nm')
        ylabel('Scattering Efficiency')
        set(gca,'fontsize',15)
        box on
        %}
        % subplot(3,1,3)
        % hold on
        % %semilogy(R_particle*1e9, CS_SPH_ED,'b','linewidth',2)
        % plot(R_particle*1e9, CS_SPH_MD,'r','linewidth',2)
        % plot(R_particle*1e9, CS_SPH_ED,'b','linewidth',2)
        % plot(R_particle*1e9, CS_SPH_EQ,'b--','linewidth',2)
        % plot(R_particle*1e9, CS_SPH_MQ,'r--','linewidth',2)
        % legend('SPH MD','SPH ED','SPH EQ','SPH MQ')
        % xlabel('Particle radius, nm')
        % ylabel('Scattering Efficiency')
        % set(gca,'fontsize',15)
        % box on
        
        
        
        %{
        figure(43)
        subplot(2,1,1)
        hold on
        %semilogy(R_particle*1e9, CS_ED,'b','linewidth',2)
        plot(R_particle*1e9, abs_SPH_MD,'r','linewidth',2)
        plot(R_particle*1e9, abs_SPH_ED,'b','linewidth',2)
        plot(R_particle*1e9, abs_SPH_MQ,'b--','linewidth',2)
        plot(R_particle*1e9, abs_SPH_EQ,'r--','linewidth',2)
        legend(' MD','ED','MQ','EQ')
        xlabel('Particle radius, nm')
        ylabel('absorption Efficiency')
        set(gca,'fontsize',15)
        box on
        
        subplot(2,1,2)
        hold on
        %semilogy(R_particle*1e9, CS_SPH_ED,'b','linewidth',2)
        plot(R_particle*1e9, abs_tot,'r','linewidth',2)
        xlabel('Particle radius, nm')
        ylabel('total abs coefficient')
        set(gca,'fontsize',15)
        box on
        %}
        
        
        %% internal temp 


        beam.power
        beam.power/ 2* params.Z *(params.n_medium*k^2)
        Pabs %= ones(length(Pabs))
        %{
        %Get n values and extrapolate
        ri_table   = readtable('MoS2_nk_avg_by_eps.csv');
        wvl_spec   = ri_table.wl * 1e-9;      % [m] 
        n_csv    = ri_table.n;
        k_csv    = ri_table.k;

        %--- choose cutoff for “tail” region -------------
        lambda_cut = 1.2e-6;
        idx_tail   = wvl_spec >= lambda_cut;

        %--- fit Cauchy only on tail ----------------------
        x_tail = (1./wvl_spec(idx_tail)).^2;
        p_n    = polyfit(x_tail, n_csv(idx_tail), 4);
        p_k    = polyfit(x_tail, k_csv(idx_tail), 4);

        %--- build extended wavelength vector -------------
        wvl_ext = linspace(min(wvl_spec), 4e-6, 2000)';  % 
        x_ext   = (1./wvl_ext).^2;

        %--- evaluate n,k: use raw up to λ₀, fit beyond ---
        n_ext = interp1(wvl_spec, n_csv, wvl_ext, 'pchip');  
        k_ext = interp1(wvl_spec, k_csv, wvl_ext, 'pchip');

        tail_idx = wvl_ext >= lambda_cut;
        n_ext(tail_idx) = polyval(p_n, x_ext(tail_idx));
        k_ext(tail_idx) = polyval(p_k, x_ext(tail_idx));


        wvl_spec = wvl_ext;
        %}

        %get the index of refraction from file
            fid = fopen(params.file_name,'r');
            if fid==-1
                error('Could not open file.');
            end

            % Prepare a storage array
            data = [];

            % Read it line by line
            tline = fgetl(fid);
            while ischar(tline)
                tline = strtrim(tline);
                % If the line starts with a digit (i.e. real data line)
                if ~isempty(tline) && ismember(tline(1), '0123456789')
                    % Parse three floats
                    vals = sscanf(tline, '%f %f %f');
                    if numel(vals)==3
                        data(end+1, :) = vals.';  %#ok<AGROW>
                    end
                end
                tline = fgetl(fid);
            end

            fclose(fid)

            % Split into your vectors
            wvl_spec = data(:,1)*1e-6;
            %n_csv      = data(:,2);
            %k_csv      = data(:,3);
            %k_csv (k_csv  == 0) =  2.8e-10;




        %
        %{
        %--- plot to check 
        figure(544);
        plot(wvl_spec*1e9, n_ext, 'ko', wvl_ext*1e9, n_ext, '-r', 'LineWidth',1.2);
        xlabel('λ (nm)'); ylabel('n(λ)');
        legend('raw data','spliced & extrapolated');
        title('Real refractive index: data + tail extrapolation');

        figure(454);
        plot(wvl_spec*1e9, k_ext, 'ko', wvl_ext*1e9, k_ext, '-b', 'LineWidth',1.2);
        xlabel('λ (nm)'); ylabel('k(λ)');
        legend('raw data','spliced & extrapolated');
        title('Extinction coefficient: data + tail extrapolation');
        %}


        %% temperature calcualtion . Here Cs_abs_tot_wl is plane wave absorption/emission! 
        %prepare abs cross section array
        Nr = numel(Cs_abs_tot_wl);             % number of particles
        first_block = Cs_abs_tot_wl{1};
        [Nrepl, Nlambda ] = size(first_block);% here 4 x 1341 expected

        % allocate
        Cs_abs_all = zeros(Nr, Nrepl, Nlambda);

        for ir = 1:Nr
            block = Cs_abs_tot_wl{ir};
            if ~isequal(size(block), [Nrepl, Nlambda])
                error('Cell %d has size [%d %d], expected [%d %d].', ir, size(block,1), size(block,2), Nrepl, Nlambda);
            end
            Cs_abs_all(ir, :, :) = block;
        end
        fprintf('Converted Cs_abs_tot_wl -> Cs_abs_all with size [%d x %d x %d]\n', size(Cs_abs_all));




        %Cs_abs_all(ir, r, :) ir is radius, r is k coefficient, and : is Cabs for
        %each wavelenght

        % physical constants
        c = params.c;
        kB = params.k_B;    T_env = params.T_env;
        emiss = 0.64;        % emissivity

        Planck_const = @(lambda,T) (2*pi * params.h * c^2) ./ (lambda.^5 .* (exp(params.h*c./(lambda*kB*T)) - 1 + eps));

        %Planck = @(lambda,T) (8*pi * h * c^2) ./ (lambda.^5 .* (exp(h*c./(lambda*kB*T)) - 1 + eps));

        EmissionSpectrum = @(lambda, T, ir, r) ...
            interp1(wvl_spec, squeeze(Cs_abs_all(ir, r, :)).', lambda, 'makima', 0) .* Planck_const(lambda, T);





        %plot emission spectra to check

        %constant emissivity
        EmissionConst = @(lambda, T, ir) emiss * 4 * pi * R_particle(ir)^2 .* Planck_const(lambda, T);
        P_net_const = @(T, ir) integral(@(lambda) (EmissionConst(lambda, T, ir)- EmissionConst(lambda, T_env, ir)), ...
                                         min(wvl_spec), max(wvl_spec), 'ArrayValued', true);

        %Power emitted by particle taking n(lambda) into account
        P_net = @(T, ir, r) integral( ...
            @(lam) EmissionSpectrum(lam, T, ir, r) - EmissionSpectrum(lam, T_env, ir, r), ...
            wvl_spec(1), wvl_spec(end), 'ArrayValued', true, 'RelTol', 1e-10, 'AbsTol', 1e-10);


        %P_net_quad = @(T, ir, r) ...
        %    quadgk(@(lambda) (EmissionSpectrum(lambda, T, ir, r) - EmissionSpectrum(lambda, T_env, ir, r)), min(wvl_spec), max(wvl_spec), 'AbsTol',1e-10,'RelTol',1e-10);





        %P_net_boole = @(T, ir, r) boole_integral( ...
        %    wvl_spec, ...
        %    EmissionSpectrum(wvl_spec, T, ir, r) - EmissionSpectrum(wvl_spec, T_env, ir, r) );

        %P_net_simpson = @(T, ir, r) simpson_integral(wvl_spec, (EmissionSpectrum(wvl_spec, T, ir, r)- EmissionSpectrum(wvl_spec, T_env, ir, r)));

        %P_net_hybrid = @(T, ir, r) hybrid_integral( ...
        %    wvl_spec, ...
        %    EmissionSpectrum(wvl_spec, T, ir, r) - EmissionSpectrum(wvl_spec, T_env, ir, r) );

        %P_net = @(T, ir, r) integral(@(lambda) (EmissionSpectrum(lambda, T, ir, r)), ...
        %                              min(wvl_spec), max(wvl_spec), 'ArrayValued', true);
        %P_net = @(T, ir, r) integral(@(lambda) (EmissionSpectrum(lambda, T, ir, r) - EmissionSpectrum(lambda, T_env, ir, r)), ...
        %                             min(wvl_spec), max(wvl_spec), 'ArrayValued', true);



        %{
        %% test
        %i0 = 1;  % index of the first particle
        beam.power


        % plot Pabs vs temperature
        %Pabs_values = [1e2,1.5e2,1e3,1.5e3,1e4,1e5]
        % Preallocate result arrays
        T_loop             = zeros(size(Pabs));
        T_const_loop       = zeros(size(Pabs));
        T_stefan_loop      = zeros(size(Pabs));

        % Loop over Pabs_values
        for j = 1:length(Pabs)
            %calculate power aborbed in watts
            Pj  = Pabs(j)
            % Solve for equilibrium temperature where net emission = Pj
            T_loop(j)       = fzero(@(T) P_net(T, i) - Pj, 300);
            T_const_loop(j) = fzero(@(T) P_net_const(T, i) - Pj, 300);
            % Stefan–Boltzmann estimate (with emissivity)
            T_stefan_loop(j) = (Pj/(emiss * params.sigma * 4*pi * R_particle(i)^2) + 300^4)^(1/4);
        end

        % Plot results with only lines (no markers)
        figure;
        plot(Pabs, T_loop, '-', 'LineWidth', 1.5);
        hold on;
        plot(Pabs, T_const_loop, '--', 'LineWidth', 1.5);
        plot(Pabs, T_stefan_loop, ':', 'LineWidth', 1.5);
        xlabel('Absorbed Power P_{abs} (W)');
        ylabel('Equilibrium Temperature T_{eq} (K)');
        legend('Full C_{abs}·B(λ,T)', '\epsilon·A·B(λ,T)', 'Stefan–Boltzmann');
        title('Equilibrium Temperature vs. P_{abs} for Particle 1');
        grid on;
        %}
        %%  

        %{
        T_vals   = [900];

        %plot planck curve
        figure(1); clf; hold on;
        for T = T_vals
            plot(wvl_spec*1e9, Planck_const(wvl_spec,T), 'DisplayName',sprintf('B(λ,%dK)',T));
        end
        xlabel('λ (nm)'); ylabel('Spectral radiance [W·sr^{-1}·m^{-3}]');
        set(gca,'fontsize',20)
        legend; grid on; title('Planck curves');



        %plot emission spectra
        figure(3); clf;hold on 
        for T = T_vals
            plot(wvl_spec*1e9, EmissionSpectrum(wvl_spec,T,i0), ...
                 'DisplayName',sprintf('C_{abs}·B(λ,%dK)',T));
                % constant-ε curve
            plot(wvl_spec*1e9, EmissionConst(wvl_spec, T,i0), 'r--', ...
                 'DisplayName', sprintf('ε·A·B(λ,%dK)', T));
        end
        xlabel('λ (nm)'); ylabel('Spectral power [W/m]');
        set(gca,'fontsize',20)
        legend; grid on; title('Emission spectra');



        %emission spectra - abs from enviornament for different temperatures
        figure(4); clf; hold on;
        lam = wvl_spec;
        for T = 500:100:1000
            plot(lam*1e9, EmissionSpectrum(lam,T,i0)-EmissionSpectrum(lam,T_env,i0), ...
                 'DisplayName',sprintf('Δ at %dK',T));
        end
        xlabel('λ (nm)'); ylabel('ΔSpectral power [W/m]');
        legend('Location','northeast'); grid on;
        set(gca,'fontsize',20)
        title('Net spectral emission Δ(λ,T)');

        %}
        %calculate temp for different particles


        % Solve equilibrium temperatures for each (radius index, replacement index)
        T_particle_array       = zeros(Nr, Nrepl);
        T_const_particle_array = zeros(Nr, Nrepl);
        T_stefan               = zeros(Nr, Nrepl);
        p_black_body           = zeros(Nr, Nrepl);

        for ir = 1:Nr %particle number
            pabsnr = Pabs(ir,:);
            for r = 1:Nrepl %number of k coefficients
                Pabs_ir = pabsnr(r);     
                % Solve for T where net emission = absorbed power
                try
                    T_particle_array(ir,r) = fzero(@(T) -P_net(T, ir, r) + Pabs_ir, 300);
                catch
                    % try different initial guess if first fails
                    try
                        T_particle_array(ir,r) = fzero(@(T) P_net(T, ir, r) - Pabs_ir, 500);
                    catch ME
                        warning('fzero failed for (ir=%d, r=%d): %s. Setting NaN', ir, r, ME.message);
                        T_particle_array(ir,r) = NaN;
                    end
                end

                % constant-emissivity solution (independent of replacement r)
                try
                    T_const_particle_array(ir,r) = fzero(@(T) P_net_const(T, ir) - Pabs_ir, 300);
                catch
                    T_const_particle_array(ir,r) = fzero(@(T) P_net_const(T, ir) - Pabs_ir, 500);
                end

                % Stefan-Boltzmann estimate
                T_stefan(ir,r) = (Pabs_ir/(emiss * params.sigma * 4 * pi * R_particle(ir)^2) + 300^4)^(1/4);

                % integrated emitted power at the equilibrium temperature
                if ~isnan(T_particle_array(ir,r))
                    p_black_body(ir,r) = P_net(T_particle_array(ir,r), ir, r);
                else
                    p_black_body(ir,r) = NaN;
                end
            end
        end



        %%
        figure(5677); clf;

        % Define colormap so each replacement index r gets its own color
        colors = lines(size(T_particle_array,2));  % Nrepl colors

        t = tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact'); 
        % use 3 rows so we can allocate 2 for top and 1 for bottom

        % === Top subplot (taller) ===
        ax1 = nexttile([2 1]); % spans 2 rows
        hold(ax1,'on');
        for r = 1:size(T_particle_array,2)
            plot(ax1, R_particle*1e9, T_particle_array(:,r), ...
                'Color', colors(r,:), 'LineWidth', 2, 'DisplayName', sprintf('rep %d', r));
        end
        ylabel(ax1, 'T_{eq} (K)');
        set(ax1, 'FontSize', 20);
        title(ax1, 'Equilibrium temperature vs. radius');
        grid(ax1, 'on');
        legend(ax1,'Location','best');

        % === Bottom subplot (shorter, dual y-axis) ===
        ax2 = nexttile; % takes 1 row
        hold(ax2,'on');

        %yyaxis(ax2, 'left'); 
        plot(ax2, R_particle*1e9, Pabs(:,1)/1e-12, 'k-', 'LineWidth', 3, 'DisplayName','Abs. efficiency');
        ylabel('P_{abs}');

        xlabel(ax2, 'Particle radius (nm)');
        set(ax2, 'FontSize', 20);
        grid(ax2, 'on');
        % ── inside the bias loop, replacing the old saveFigures call ──────────
        biasSign = 'neg';
        if currentBias > 0, biasSign = 'pos'; end
        biasTag = sprintf('%s%.1fpN', biasSign, abs(currentBias)*1e12);
        
        % Save bias-varying figures every iteration
        saveFiguresTagged(outDir, matName, biasTag, [2, 16]);
        
        % Save unbiased figures only on the first bias iteration
        if biasIdx == 1
            unbiasedDir = fullfile(baseDir, sprintf('figs_%s_unbiased', matName));
            if ~exist(unbiasedDir, 'dir'), mkdir(unbiasedDir); end
            saveFiguresTagged(unbiasedDir, matName, 'unbiased', [1, 13,5677]);%add figure number here to also save it!
        end
        
    end
end

fprintf('\nAll materials done!\n');
%%
% figure(4545); 
% subplot(1,2,1)
% plot(wvl_spec,EmissionSpectrum(wvl_spec,T_particle_array(1,1), 1, 1) , 'LineWidth', 1.8);
% grid on;
% xlabel('Wavelength');
% ylabel('Emission spectrum');
% title(sprintf('Emission Spectrum (T = %g K, ir = %d, r = %d)', T, ir, r));
% subplot(1,2,2)
% plot(wvl_spec,Cs_abs_tot_wl{1}(1,:), 'LineWidth', 1.8);
% grid on;
% xlabel('Wavelength');
% ylabel('C_{abs}');
% title('absorption cross section of plane wave illumination');
% subplot(3,1,3)
% plot(wvl_spec,Planck_const(wvl_spec,T_particle_array(1,1)), 'LineWidth', 1.8);
% grid on;
% xlabel('Wavelength');
% ylabel('P');
% title('planck spectrum at equilibrium temp ');



%{
T_env = params.T_env;
Tmax  = 50000;
Np    = numel(R_particle);

% pre‐allocate
T_particle_array = zeros(size(R_particle));
residual_min     = zeros(size(R_particle));
T_const_particle_array = zeros(size(R_particle));
residual_min_const    = zeros(size(R_particle));
% pick one particle to *visualize* (you can change i0)
i0 = 1;


% 2) Find the minimizer with fminbnd and mark it
objective = @(T) (P_net(T,i0) + Pabs(i0)).^2;
objectiveconst = @(T) (P_net_const(T,i0) + Pabs(i0));
T_range = linspace(T_env, Tmax, 500);   % temperature range to visualize
objective_vals = arrayfun(objective, T_range);

figure;
plot(T_range, objective_vals, 'b-', 'LineWidth', 1.5);
xlabel('Temperature (K)');
ylabel('Objective: (P_{net} + P_{abs})^2');
title(sprintf('Objective function for particle i = %d', i0));
grid on;

% Mark minimum found with fminbnd
[T_eq0, fval0] = fminbnd(objective, T_env, Tmax);
hold on;
plot(T_eq0, fval0, 'ro', 'MarkerSize', 8, 'DisplayName', sprintf('Min: %.1f K', T_eq0));
legend;
[T_eq0, fval0] = fminbnd(objective, T_env, Tmax);
hold on;
plot(T_eq0, fval0, 'ro', 'MarkerSize',8, 'DisplayName',sprintf('min at %.1fK',T_eq0));
legend('Objective','Minimum');


% 3) Now loop over all particles to record their minima
for i = 1:Np
    objective_i = @(T) (P_net(T,i) + Pabs(i)).^2;
    objectiveconst_i = @(T) (P_net_const(T,i) + Pabs(i)).^2;
    [T_particle_array(i), residual_min(i)] = fminbnd(objective_i, T_env, Tmax);
    [T_const_particle_array(i), residual_min_const(i)] = fminbnd(objectiveconst_i, T_env, Tmax);
end

% 5) Plot equilibrium temperature vs radius
figure(11); clf;
plot(R_particle*1e9, T_particle_array, 'o-','LineWidth',1.5);
hold on
plot(R_particle * 1e9, T_const_particle_array, '-o', 'LineWidth', 2);
xlabel('Particle radius (nm)');
ylabel('T_{eq} (K)');
legend('C_{abs}·B(λ,%dK)', 'ε·A·B(λ,%dK)' )
title('Equilibrium temperature vs. radius');
grid on;

%}
 
%{
figure; hold on;
for T = T_values
    exponent = params.h * params.c ./ (lambdablack * params.k_B * T);
    safe_exponent = min(exponent, 700); % Prevent overflow
    planck_spectrum = (2 * pi * params.h * params.c^2) ./ ...
        (lambdablack.^5 .* (exp(safe_exponent) - 1 + eps));
    
    plot(lambdablack * 1e9, planck_spectrum, 'DisplayName', ['T = ', num2str(T), ' K']);
end
disp(max(exponent)); % If >700, it's causing issues
xlabel('Wavelength (nm)');
ylabel('Spectral Radiance');
title('Planck Spectrum (Fixed)');
legend;
grid on;
%}

%{
% Loop over the different particle radii
for i = 1:length(R_particle)
    % Planck function for spectral radiance

    planck_spectrum_before = @(lambda, T) (2 * pi * params.h * params.c^2) ./ ...
        (lambda.^5 .* (exp(params.h * params.c ./ (lambda * params.k_B * T)) - 1 + eps));


    figure(101)
    plot(wvl_spec,-planck_spectrum_before(wvl_spec,1000))
    xlabel('wvl');
    ylabel('spectral radiance');
    title('Checking how 1000K spectrum alone looks like');


    Cs_abs_values = cell2mat(Cs_abs_tot_wl(i)); % Convert to numeric array
planck_spectrum = @(lambda, T) interp1(wvl_spec, Cs_abs_values, lambda, 'linear', 0) .* ...
        ((2 * pi * params.h * params.c^2) ./ ...
        (lambda.^5 .* (exp(params.h * params.c ./ (lambda * params.k_B * T)) - 1 + eps)));
        % Net radiated power function using absorption cross-section

    % Define integration with adaptive quadrature
     power_radiated_net = @(T) -integral(@(lambda) planck_spectrum(lambda, T), min(wvl_spec), max(wvl_spec)) ...
                              + integral(@(lambda) planck_spectrum(lambda, params.T_env), min(wvl_spec), max(wvl_spec));
%{
    test_spec_b = -planck_spectrum_before(lambdablack, 1000);
    test_spec_a = -planck_spectrum(lambdablack,1000);
    test_abs = Cs_abs_values(500)
    test_spect_b = test_spec_b(500)
    test_spect_a = test_spec_a(500)
    test_abs*test_spect_b

    test_spect*test_abs
%}

    figure(102)  
    plot(wvl_spec,Cs_abs_tot_wl{1})
    xlabel('wvl');
    ylabel('spectral radiance');
    title('Checking how abs looks like');
    
    figure(103)  
    plot(wvl_spec,-planck_spectrum(wvl_spec,1000))
    xlabel('wvl');
    ylabel('spectral radiance');
    title('Checking how -spec with abs looks like');


    figure(104)
    plot(wvl_spec, -planck_spectrum(wvl_spec, 1000)+planck_spectrum(wvl_spec,300));
    xlabel('wvl');
    ylabel('power rad');
    title('Checking power net with abs');
    testitest = power_radiated_net(1000)

    % Use fzero to solve for T_particle such that the net radiated power equals P_abs
    T_guess = 300; % Initial guess for temperature in Kelvin
    T_particle_array(i) = fzero(@(T) power_radiated_net(T) + Pabs(i), T_guess);
end

% Display results
disp(table(R_particle(:)*1e9, T_particle_array(:), 'VariableNames', {'Radius_nm', 'Temperature_K'}));

% Plot results

figure;
plot(R_particle * 1e9, T_particle_array, 'o', 'LineWidth', 2);
xlabel('Particle Radius (nm)');
ylabel('Equilibrium Temperature (K)');
title('using abs cross section dependent on wavelenght');
grid on;

%}


function I = simpson_integral(x, y)

    x = x(:); y = y(:);
    N = numel(x);
    if N < 3
        error('Need at least 3 points.');
    end
    if mod(N,2) == 0
        error('Simpson requires odd number of sample points (even number of intervals).');
    end

    h = diff(x);
    % check near-uniform spacing tolerance
    tol = 1e-8 * max(1, abs(x(1)));
    if any(abs(h - h(1)) > tol)
        warning('x is not evenly spaced. Simpson assumes uniform spacing; result may be inaccurate.');
    end
    h0 = h(1);

    % composite Simpson
    I = h0/3 * ( y(1) + y(end) + 4*sum(y(2:2:end-1)) + 2*sum(y(3:2:end-2)) );
end
function I = boole_integral(x, y)
    % Composite Boole's rule (4th-order Newton–Cotes)
    % x must be equally spaced
    % Number of intervals must be a multiple of 4 (N = 4m + 1 points)

    N = numel(x);
    if mod(N-1,4) ~= 0
        error('Boole requires N = 4m+1 points (number of intervals multiple of 4).');
    end

    h = x(2) - x(1);  % uniform spacing check
    if any(abs(diff(x) - h) > 1e-12)
        error('x must be equally spaced.');
    end

    I = 0;
    % Loop over blocks of 4 subintervals (5 points)
    for i = 1:4:N-1
        f0 = y(i);
        f1 = y(i+1);
        f2 = y(i+2);
        f3 = y(i+3);
        f4 = y(i+4);
        I = I + (2*h/45) * (7*f0 + 32*f1 + 12*f2 + 32*f3 + 7*f4);
    end
end
function I = hybrid_integral(x, y)
    % Hybrid integrator:
    % - Uses Boole's rule (4th-order Newton–Cotes) on as many intervals as possible
    % - Falls back to Simpson's rule (2nd-order) or trapezoidal for leftovers
    %
    % Requirements:
    %   x must be equally spaced
    
    N = numel(x);
    h = x(2) - x(1);
    if any(abs(diff(x) - h) > 1e-12)
        error('x must be equally spaced.');
    end

    I = 0;
    i = 1;

    % Use as many Boole blocks (4 subintervals = 5 points) as possible
    while (i + 4) <= N
        f0 = y(i);
        f1 = y(i+1);
        f2 = y(i+2);
        f3 = y(i+3);
        f4 = y(i+4);
        I = I + (2*h/45) * (7*f0 + 32*f1 + 12*f2 + 32*f3 + 7*f4);
        i = i + 4;
    end

    % Leftovers: check how many points remain
    leftover = N - i + 1;

    if leftover == 3
        % Simpson’s rule (2 subintervals, 3 points)
        f0 = y(i);
        f1 = y(i+1);
        f2 = y(i+2);
        I = I + (h/3) * (f0 + 4*f1 + f2);
    elseif leftover == 2
        % Trapezoidal rule (1 subinterval, 2 points)
        f0 = y(i);
        f1 = y(i+1);
        I = I + (h/2) * (f0 + f1);
    elseif leftover == 1
        % Single point → no contribution
        % (shouldn’t happen unless N < 2)
    end
end

function params = getMaterialParams(materialName)


    materials.wse2.n_particle = 3.99 + 6.0e-9*1i;
    materials.wse2.Dens       = 9.32 * 1000;
    materials.wse2.file_name  = 'wse2refindexdata.txt';

    materials.mote2.n_particle = 4.84 + 3.0e-8*1i;
    materials.mote2.Dens       = 7.99 * 1000;
    materials.mote2.file_name  = 'mote2refindexdata.txt';

    materials.ws2.n_particle = 3.79 + 2.83e-10*1i;
    materials.ws2.Dens       = 7.50 * 1000;
    materials.ws2.file_name  = 'ws2refindexdata.txt';

    materials.mose2.n_particle = 4.22 + 1.0e-7*1i;
    materials.mose2.Dens       = 6.99 * 1000;
    materials.mose2.file_name  = 'mose2refindexdata.txt';

    materials.mos2.n_particle = 3.76 +2.37e-11*1i;
    materials.mos2.Dens       = 5.06 * 1000;
    materials.mos2.file_name  = 'mos2refindexdata.txt';

    materials.si.n_particle = 3.76 + 1e-15*1i;
    materials.si.Dens       = 2.32 * 1000;
    materials.si.file_name  = 'sirefindexdata.txt';

    % Make input case-insensitive
    materialName = lower(materialName);

    if isfield(materials, materialName)
        params = materials.(materialName);
    else
        error('Unknown material: %s', materialName);
    end

end
function saveFiguresTagged(outDir, matName, tag, figNums)
% Saves specific figures with a tag baked into the filename.
% e.g. mos2_fig2_neg0.5pN.fig  or  mos2_fig1_unbiased.fig
    for k = 1:length(figNums)
        n   = figNums(k);
        fig = findobj('Type', 'figure', 'Number', n);
        if isempty(fig)
            fprintf('  [SKIP] figure(%d) not open.\n', n);
            continue
        end
        fname = fullfile(outDir, sprintf('%s_fig%d_%s.fig', matName, n, tag));
        savefig(fig, fname);
        fprintf('  [SAVED] %s\n', fname);
    end
end

function saveFigures(outDir, matName)
% Kept for backwards compatibility — saves ALL open figures.
% Not called in the new flow but left in case you need it.
    figHandles = findall(0, 'Type', 'figure');
    for f = 1:length(figHandles)
        fig   = figHandles(f);
        fname = fullfile(outDir, sprintf('%s_fig%d.fig', matName, fig.Number));
        savefig(fig, fname);
    end
    fprintf('Saved %d figures to %s\n', length(figHandles), outDir);
end
