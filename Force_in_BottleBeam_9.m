% function Force_in_BottleBeam VERSION # 9
% Analysis of force multipolar contributions to overal optical force in
% the bottle beam 

%% Random commments and thoughts 

% Direciton of propagation is in +z direction (cross checked with paper
% and the pushing of particle by scatt force)
%beam power: It is stated in documentation that adding the beams just adds the a and b coeffs. And the power gets calculated by OTT by doing sum(abs(a).^2)+sum(abs(b).^2)
%added loop for different bias force.


function [range_ott, Fottz, Fottx, Fotty, Fottx_comp, z_cart, ...
          Cs_scMDfull, Cs_scEDfull, Cs_scEQfull, Cs_scMQfull, ...
          Cs_abs_MD, Cs_abs_ED, Cs_abs_EQ, Cs_abs_MQ, beam, ...
          Cs_abs_tot_wl, depths, a_at_1550, b_at_1550, ...
          inc_MDfull, inc_EDfull, inc_EQfull, inc_MQfull, ...
          Fottz_comp, depths_comp] = Force_in_BottleBeam_9(R_particle, params)
addpath('./ott-master');

%% List of parameters 
%ri_table = readtable('ws2refindexdata.txt');  % load file



k = 2 * pi /params.wl_0; % wavenumber 
params.c = 3e8;
P0 = 1;
%w1 = 0.5 * 1e-6;
%Pnorm=1/ (2* params.Z *(params.n_medium* k)^2);  % weird variable corresponding to some dimensional poweer

%H0=E0/params.Z;

%Power normaliZation coefficient (some random parameter used in OTT?)
p0=1*1e-17;

F0=0.8*1/3e8; %[N] units of force P[W]/c


%% Beam generation

% Which of the three traps to build is chosen via params.trapType
% ('gaussian_standing', 'bottle_standing', or 'bottle_single'), set in
% main_v8.m before the run. buildTrapBeam.m contains the exact same
% beam-construction math that used to be written out here inline (the
% 'bottle_single' branch below is byte-for-byte identical to before,
% just moved into the shared helper so main_v8.m uses the same beam).
if ~isfield(params, 'trapType') || isempty(params.trapType)
    trapTypeDisp = 'bottle_single';
else
    trapTypeDisp = params.trapType;
end
switch trapTypeDisp
    case 'gaussian_standing'
        disp('gaussian standing wave (counter-propagating)')
    case 'bottle_standing'
        disp('bottle-beam standing wave (counter-propagating)')
    otherwise
        if isfield(params,'Gaussian_LGaussian') && params.Gaussian_LGaussian == 0
            disp('gaussian gaussian beam')
        else
            disp('gaussian Laguerre beam')
        end
end

beam = buildTrapBeam(params);

%E0=sqrt(4*params.Z*P0/w_bottle^2/pi); % [V/m] units of electric field amplitude


%p0=beam.power*p0;
%% Beam visualization
if params.beam_vis_flag==1
    beamVisualisation(beam,params.plane_flag,params.wl_0)
end 

%% Polarizabilities
%[alpha_E,alpha_M,alpha_QE,alpha_QM]=Alpha(R_particle, params); 

%% Setup the T-matrix for the particle
T = ott.Tmatrix.simple('sphere', R_particle, 'wavelength0', params.wl_0, ...
    'index_medium', params.n_medium, 'index_particle', params.n_particle,'Nmax', params.Nmax);

%disp(['T-matrix calculation took ' num2str(toc) ' seconds']);




% Computing the scattering coefficients
%P0(i)=sum(abs(beam.a).^2)+sum(abs(beam.b).^2);

scat_tmp=T.data*[beam.a;beam.b];
for s=1:params.Nmax*(params.Nmax+2)
    scat.p(s)=scat_tmp(s); % scattered magnetic components
    scat.q(s)=scat_tmp(params.Nmax*(params.Nmax+2)+s); %scattered electric components
end 

% CUT T-MATRIX DOWN TO DIPOLE
% Make empty T-matrix
%data_D = zeros(2*params.Nmax*(params.Nmax+2),2*params.Nmax*(params.Nmax+2));
data_ED = zeros(2*params.Nmax*(params.Nmax+2),2*params.Nmax*(params.Nmax+2));
data_MD = zeros(2*params.Nmax*(params.Nmax+2),2*params.Nmax*(params.Nmax+2));
data_EQ = zeros(2*params.Nmax*(params.Nmax+2),2*params.Nmax*(params.Nmax+2));
data_MQ = zeros(2*params.Nmax*(params.Nmax+2),2*params.Nmax*(params.Nmax+2));
% MD-component

data_MD(1:3,1:3) = T.data(1:3,1:3); %magnetic dipoles
data_ED(params.Nmax*(params.Nmax+2)+1:params.Nmax*(params.Nmax+2)+3,params.Nmax*(params.Nmax+2)+1:params.Nmax*(params.Nmax+2)+3) =...
    T.data(params.Nmax*(params.Nmax+2)+1:params.Nmax*(params.Nmax+2)+3,params.Nmax*(params.Nmax+2)+1:params.Nmax*(params.Nmax+2)+3); %electric dipoles
data_D=data_ED+data_MD;

data_MQ(4:9, 4:9) = T.data(4:9, 4:9); %magnetic quadrupoles
data_EQ(params.Nmax*(params.Nmax+2)+4:params.Nmax*(params.Nmax+2)+9, params.Nmax*(params.Nmax+2)+4:params.Nmax*(params.Nmax+2)+9) = ...
    T.data(params.Nmax*(params.Nmax+2)+4:params.Nmax*(params.Nmax+2)+9, params.Nmax*(params.Nmax+2)+4:params.Nmax*(params.Nmax+2)+9); %electric quadrupoles
data_Q=data_EQ+data_MQ;


% Generate new Dipole T-matrix, custom
T_ED = ott.Tmatrix(data_ED, 'scattered');
T_MD = ott.Tmatrix(data_MD, 'scattered');
T_D = ott.Tmatrix(data_D, 'scattered');

T_EQ = ott.Tmatrix(data_EQ, 'scattered');
T_MQ = ott.Tmatrix(data_MQ, 'scattered');
T_Q = ott.Tmatrix(data_Q, 'scattered');



%T_ED.data=0;
% for j=1:params.Nmax
%     llM=1+(j-1)*(j+1);
%     llE=params.Nmax*(params.Nmax+2)+ llM;
%     MagA(j,i)=sum(abs(scat(llM:llM+2*j)).^2);
%     ElA(j,i)=sum(abs(scat(llE:llE+2*j)).^2);
% end


%}
%% Spectrum plot - plotting the scattering spectrum of particle not using OTT and then using OTT


    %for silica 
    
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
    
    fclose(fid);
    
    % Split into your vectors
    wvl_spec = data(:,1)*1e-6;
    n_csv      = data(:,2);
    k_csv      = data(:,3);

    %{
    figure()
    plot(wvl_spec*1e9, n_csv,'LineWidth',2);
    hold on
    plot(wvl_spec*1e9, k_csv,'LineWidth',2);
    xlabel('λ (nm)'); ylabel('n(λ)');
    legend('n','k');
    title('Real refractive index ws2 refindexdata');
%}

replacements = [imag(params.n_particle), 1e-11, 1e-12, 1e-13];
Nrepl = numel(replacements);

% mask of positions where the CSV had zero k
k_zero_mask = (k_csv == 0);

first_zero_idx = find(k_zero_mask, 1, 'first');

% Choose how many indices before to start the mask
shift_before = 25;  
new_start_idx = max(1, first_zero_idx - shift_before);

% shifted mask
k_zero_mask_shifted = false(size(k_csv));
if ~isempty(first_zero_idx)
    k_zero_mask_shifted(new_start_idx:end) = true;
end


%{
figure;
hold on;
plot(wvl_spec*1e9, k_csv, 'LineWidth', 2, 'DisplayName', 'Original k');
plot(wvl_spec*1e9, k_csv_mod, 'LineWidth', 2, 'DisplayName', 'Modified k');
plot(wvl_spec(k_zero_mask_shifted)*1e9, k_csv(k_zero_mask_shifted), 'ro', ...
     'DisplayName', 'Mask region');
xlabel('Wavelength (nm)');
ylabel('k');
legend('Location', 'best');
title(sprintf('k(λ) with mask starting %d indices before zeros', shift_before));
grid on;
%}
% Preallocate output: rows = replacement choices, cols = wavelengths
Nlambda = length(wvl_spec);
Cs_abs_tot_wl = zeros(Nrepl, Nlambda);
Cext_mat = zeros(Nrepl, Nlambda);
Csca_mat = zeros(Nrepl, Nlambda);
%Cs_abs_tot_wl = zeros(Nr, Nrepl, Nlambda);


% Prepare constants
R = R_particle;
lambda_vec = wvl_spec;

% Loop over wavelengths. Compute wavelength-only quantities once.
for idx = 1:Nlambda
    lambda = lambda_vec(idx);
    k_med = 2*pi / lambda;
    x = k_med * R;
    % local Nmax
    Nmax = ceil(2 + x + 4*x^(1/3));
    n = (1:Nmax).';
    orders = (0:(Nmax+1)).';
    
    % wavelength-only spherical Bessel for x
    jn_x = sqrt(pi./(2*x)) .* besselj(orders + 0.5, x);
    yn_x = sqrt(pi./(2*x)) .* bessely(orders + 0.5, x);

    psi_x_all  = x .* jn_x;
    chi_x_all  = -x .* yn_x;
    xi_x_all   = psi_x_all + 1i .* chi_x_all;

    psi_x    = psi_x_all(2:end-1);
    psi_x_m1 = psi_x_all(1:end-2);
    xi_x     = xi_x_all(2:end-1);
    xi_x_m1  = xi_x_all(1:end-2);

    psi_x_p = psi_x_m1 - (n./x) .* psi_x;
    xi_x_p  = xi_x_m1  - (n./x) .* xi_x;

    % For each replacement: build a modified k vector only for the zero entries
    for r = 1:Nrepl
        % create modified k_csv for this replacement (only change zeros)
        k_csv_mod = k_csv;                 % keep original non-zero values
        if any(k_zero_mask_shifted)
            k_csv_mod(k_zero_mask_shifted) = replacements(r);
        end
        % complex refractive index for this wavelength
        m = n_csv(idx) - 1i * k_csv_mod(idx);

        % compute m-dependent spherical Bessel for m*x
        jn_mx = sqrt(pi./(2*m*x)) .* besselj(orders + 0.5, m*x);
        psi_mx_all = m*x .* jn_mx;

        psi_mx    = psi_mx_all(2:end-1);
        psi_mx_m1 = psi_mx_all(1:end-2);

        psi_mx_p = psi_mx_m1 - (n./(m*x)) .* psi_mx;

        % Mie coefficients
        a_n = (m .* psi_mx .* psi_x_p - psi_x .* psi_mx_p) ...
              ./ (m .* psi_mx .* xi_x_p - xi_x .* psi_mx_p);
        b_n = (psi_mx .* psi_x_p - m .* psi_x .* psi_mx_p) ...
              ./ (psi_mx .* xi_x_p - m .* xi_x .* psi_mx_p);
        % store multipole contributions (per wavelength, per replacement)
        Csca_MD(r, idx) = b_n(1);%abs(b_n(1))^2;
        Csca_ED(r, idx) = a_n(1);%(2*pi / k_med^2) * (2*1 + 1) *
        
        Csca_MQ(r, idx) = b_n(2);
        Csca_EQ(r, idx) = a_n(2);

        % cross sections
        Cext = (2*pi / k_med^2) * sum((2*n + 1) .* real(a_n + b_n));
        Csca = (2*pi / k_med^2) * sum((2*n + 1) .* (abs(a_n).^2 + abs(b_n).^2));
        Cabs = Cext - Csca;

        Cext_mat(r, idx) = Cext;
        Csca_mat(r, idx) = Csca;
        Cs_abs_tot_wl(r, idx) = Cabs;
    end
end

% Cs_abs_tot_wl: Nrepl x Nlambda where row r corresponds to replacements(r)
%save the a and b coefficients for 1550nm for each radius 
[~, idx_1550] = min(abs(wvl_spec - params.wl_0));
a_at_1550  = {Csca_ED(1,idx_1550),Csca_MD(1,idx_1550)};%
b_at_1550 = {Csca_EQ(1,idx_1550),Csca_MQ(1,idx_1550)};%
%{
figure; clf
tiledlayout(2,1,'TileSpacing','compact','Padding','compact')

nexttile
hold on
plot(wvl_spec, real(1i*params.mu_0*6*pi*Csca_MD(1,:)/k^3), 'b',  'linewidth', 2)
plot(wvl_spec, real(1i*6*pi*params.eps_0*Csca_ED(1,:)/k^3), 'r',  'linewidth', 2)
plot(wvl_spec, 1i*40*pi*params.mu_0*Csca_MQ(1,:)/k^5, 'b--',  'linewidth', 2)
plot(wvl_spec, 1i*40*pi*params.eps_0*Csca_EQ(1,:)/k^5, 'r--',  'linewidth', 2)
%}
%%
    
% wvl_spec=linspace(1350,1650,100)*1e-9;% Wavelength sweep [m]
% k_spec=2*pi./wvl_spec;
% 
% % T-matrix spectrum 
% Nmax_spec=15; % different maximal order for spectrum 
% 
% 
% CS_scM_spec(1:Nmax_spec, 1:length(wvl_spec))=0;
% CS_scE_spec=CS_scM_spec;
% CS_extE_spec=CS_scM_spec;
% CS_extM_spec=CS_scM_spec;
% Power_incM_spec=CS_scM_spec;
% Power_incE_spec=CS_scM_spec;
% t_E=CS_scM_spec;
% t_M=CS_scM_spec;
% M_sc_amp(1:Nmax_spec, 1:length(wvl_spec))=0;
% E_sc_amp=M_sc_amp;
% 
% Pinc_spec=zeros(1,length(wvl_spec));
% for i=1:length(wvl_spec)
%     %Create a T-matrix for a sphere        
%     Tspec = ott.Tmatrix.simple('sphere', R_particle, 'wavelength0', wvl_spec(i), ...
%     'index_medium', params.n_medium, 'index_particle', params.n_particle,'Nmax', Nmax_spec);
%     NA1_spec = params.n_medium * sin(wvl_spec(i) / pi / params.w1 / params.n_medium)
%     NA2_spec = params.n_medium * sin(wvl_spec(i)/ pi / params.w2 / params.n_medium)
%         % NA1_spec = 0.31;
%         % NA2_spec = 0.57;
% 
% 
%     %beam generation 
%     if params.Gaussian_LGaussian == 0
%         beam1spec = ott.BscPmGauss('NA', NA1_spec, 'polarisation', [ 1 1i ], 'index_medium', params.n_medium, 'wavelength0',  wvl_spec(i),'Nmax', Nmax_spec,'power',params.p1);
%         beam2spec = ott.BscPmGauss('NA', NA2_spec, 'polarisation', [ 1 1i ], 'index_medium', params.n_medium, 'wavelength0',  wvl_spec(i),'Nmax', Nmax_spec,'power',params.p2);
% 
%         beamspec = beam1spec-beam2spec;
%         beamspec.power =1;
%     elseif params.Gaussian_LGaussian == 1
% 
%         beam1spec = ott.BscPmGauss('NA', NA1_spec, 'polarisation', [ 1 1i ], 'index_medium', params.n_medium, 'wavelength0', wvl_spec(i),'Nmax', Nmax_spec,'power',1)
%         beam2spec = ott.BscPmGauss('lg',[1 0],'NA', NA2_spec, 'polarisation', [ 1 1i ], 'index_medium', params.n_medium, 'wavelength0', wvl_spec(i),'Nmax', Nmax_spec,'power',2.082)
% 
%         beamspec = beam1spec-beam2spec;
%         beamspec.power =1;
%     end
% 
%     % Finding the scattering amplitudes with the T-matrix
%     scat_spec_tmp=Tspec.data*[beamspec.a;beamspec.b];
%     a=full(beamspec.a); %converting from sparse to full format
%     b=full(beamspec.b);
% 
%     t=diag(full(Tspec.data));
% 
%     Pinc_spec(i)=sum(abs(a).^2)+sum(abs(b).^2);
% 
%     for s=1:Nmax_spec*(Nmax_spec+2)
%       scatspec.p(s)=scat_spec_tmp(s); % scattered magnetic components
%       scatspec.q(s)=scat_spec_tmp(Nmax_spec*(Nmax_spec+2)+s); %scattered electric components
%     end 
% 
%     p=full(scatspec.p).'; %converting from sparse to full format
%     q=full(scatspec.q).';
% 
%     for j=1:Nmax_spec
%         ll=1+(j-1)*(j+1); % number of multipoles with number less than j
%         % Multipole amplitudes: 
%         %E_sc_amp(j,Nmax_spec+1-j:Nmax_spec+1+j,i)=(real(q(ll:ll+2*j))); % m=0 corresponds to Nmax_spec+1 position in the row
%         %M_sc_amp(j,Nmax_spec+1-j:Nmax_spec+1+j,i)=(real(p(ll:ll+2*j)));
%             % temporary solution
%         E_sc_amp(j,i)=(q(ll+2*j-j+1)); % m=0 corresponds to Nmax_spec+1 position in the row
%         M_sc_amp(j,i)=(p(ll+2*j-j+1)); % m=0 corresponds to Nmax_spec+1 position in the row
%         % t-matrix elements
%         t_M(j,i)=t(ll);
%         t_E(j,i)=t(Nmax_spec*(Nmax_spec+2)+ll);
% 
% 
%       %Incident beam power
%         Power_incM_spec(j,i)=sum(abs(a(ll:ll+2*j)).^2);
%         Power_incE_spec(j,i)=sum(abs(b(ll:ll+2*j)).^2);
% 
%         % Cross sections
%         CS_scM_spec(j,i)=sum(abs(p(ll:ll+2*j)).^2);
%         CS_scE_spec(j,i)=sum(abs(q(ll:ll+2*j)).^2);
% 
%         CS_extM_spec(j,i)=-real(sum(a(ll:ll+2*j).*conj(p(ll:ll+2*j))));
%         CS_extE_spec(j,i)=-real(sum(b(ll:ll+2*j).*conj(q(ll:ll+2*j))));
% 
%     end
% end 
% 
% % Efficiency
% Q_extMD_spec=CS_extM_spec(1,:)./Pinc_spec;
% Q_extMQ_spec=CS_extM_spec(2,:)./Pinc_spec;
% Q_extED_spec=CS_extE_spec(1,:)./Pinc_spec;
% Q_extEQ_spec=CS_extE_spec(2,:)./Pinc_spec;
% 
% Q_scMD_spec=CS_scM_spec(1,:)./Pinc_spec;
% Q_scMQ_spec=CS_scM_spec(2,:)./Pinc_spec;
% Q_scED_spec=CS_scE_spec(1,:)./Pinc_spec;
% Q_scEQ_spec=CS_scE_spec(2,:)./Pinc_spec;
% 
% 
% Q_scM_spec=sum(CS_scM_spec,1)./Pinc_spec;
% Q_scE_spec=sum(CS_scE_spec,1)./Pinc_spec;
% Q_extM_spec=sum(CS_extM_spec,1)./Pinc_spec;
% Q_extE_spec=sum(CS_extE_spec,1)./Pinc_spec;
% 
% Q_sc_spec=Q_scM_spec+Q_scE_spec;
% Q_ext_spec=Q_extM_spec+Q_extE_spec;
% NN=(2*k_spec.^2*R_particle.^2*pi); %Normalization constant!!! To be corrected... 
% 
% %%
% % plot the ED,MD,EQ,MQ scattering efficiencies 
% figure(21)
% 
% hold on 
% 
% plot(wvl_spec*1e9,Q_scMD_spec,'r','linewidth',2)
% plot(wvl_spec*1e9,Q_scMQ_spec,'r--','linewidth',2)
% plot(wvl_spec*1e9,Q_scM_spec,'r-.','linewidth',2)
% 
% plot(wvl_spec*1e9,Q_scED_spec,'b','linewidth',2)
% plot(wvl_spec*1e9,Q_scEQ_spec,'b--','linewidth',2)
% plot(wvl_spec*1e9,Q_scE_spec,'b-.','linewidth',2)
% 
% hold off
% xlabel('Wavlength, nm')
% ylabel('Efficiency')
% legend('MD','MQ','Total Magnetic','ED', 'EQ', 'Total Electric')
% title('Scattering efficiencies')
% box on
% set(gca,'fontsize',15)
% 
% % plot the ED,MD,EQ,MQ amplitudes in th eincident field
% figure(22)
% hold on 
% 
% plot(wvl_spec*1e9,Power_incM_spec(1,:),'r','linewidth',2)
% plot(wvl_spec*1e9,Power_incM_spec(2,:),'r-.','linewidth',2)
% 
% plot(wvl_spec*1e9,Power_incE_spec(1,:),'b','linewidth',2)
% plot(wvl_spec*1e9,Power_incE_spec(2,:),'b--','linewidth',2)
% 
% hold off
% xlabel('Wavlength, nm')
% ylabel('Efficiency')
% legend('MD','MQ','ED', 'EQ')
% title('Power of incident mulptipoles')
% box on
% set(gca,'fontsize',15)
% 
% % plot the ED,MD,EQ,MQ amplitudes of T-matrix (polarizabilitites)
% % for polarizabilitites proper prefactor should be added! 
% figure(23)
% 
% 
% hold on 
% 
% plot(wvl_spec*1e9,real(-1i*t_M(1,:)),'r','linewidth',2)
% plot(wvl_spec*1e9,imag(-1i*t_M(1,:)),'r--','linewidth',2)
% plot(wvl_spec*1e9,real(-1i*t_M(2,:)),'m','linewidth',2)
% plot(wvl_spec*1e9,imag(-1i*t_M(2,:)),'m--','linewidth',2)
% 
% plot(wvl_spec*1e9,real(-1i*t_E(1,:)),'b','linewidth',2)
% plot(wvl_spec*1e9,imag(-1i*t_E(1,:)),'b--','linewidth',2)
% plot(wvl_spec*1e9,real(-1i*t_E(2,:)),'c','linewidth',2)
% plot(wvl_spec*1e9,imag(-1i*t_E(2,:)),'c--','linewidth',2)
% 
% 
% 
% xlabel('Wavlength, nm')
% ylabel('Polarizabilities')
% legend('Re(\alpha_{MD})','Im(\alpha_{MD})', 'Re(\alpha_{MQ})','Im(\alpha_{MQ})','Re(\alpha_{ED})','Im(\alpha_{ED})', 'Re(\alpha_{EQ})','Im(\alpha_{EQ})')
% title('Polarizabilitites')
% box on
% set(gca,'fontsize',15)
% 
% hold off
% 
% figure(24)
% 
% 
% hold on 
% 
% plot(wvl_spec*1e9,imag(M_sc_amp(1,:)),'r','linewidth',2)
% plot(wvl_spec*1e9,-real(M_sc_amp(2,:)),'r--','linewidth',2)
% 
% plot(wvl_spec*1e9,imag(E_sc_amp(1,:)),'b','linewidth',2)
% plot(wvl_spec*1e9,-real(E_sc_amp(2,:)),'b--','linewidth',2)
% 
% 
% 
% xlabel('Wavlength, nm')
% ylabel('Polarizabilities')
% legend('MD','MQ','ED','EQ')
% title('Scattering amplitudes')
% box on
% set(gca,'fontsize',15)
% 
% hold off

% %plot using OTT
% wvl_spec=linspace(1350,1650,100)*1e-9;% Wavelength sweep [m]
% Nlambda = length(wvl_spec);
% inc_MD = zeros(Nlambda, 1);
% inc_ED = zeros(Nlambda, 1);
% inc_MQ = zeros(Nlambda, 1);
% inc_EQ = zeros(Nlambda, 1);
% sc_MD = zeros(Nlambda, 1);   % magnetic dipole    j=1, p
% sc_ED = zeros(Nlambda, 1);   % electric dipole    j=1, q
% sc_MQ = zeros(Nlambda, 1);   % magnetic quadrupole j=2, p
% sc_EQ = zeros(Nlambda, 1);   % electric quadrupole j=2, q
% a_nn = zeros(params.Nmax, Nlambda); % electric
% b_nn = zeros(params.Nmax, Nlambda); % magnetic
% E_sc_amp = zeros(params.Nmax, Nlambda);
% M_sc_amp = E_sc_amp;
% 
% for i = 1:length(wvl_spec)
%     n_current = n_csv(i)+1j*k_csv(i);
%     %n_current = params.n_particle
% 
%     Tspec = ott.Tmatrix.simple('sphere', R_particle, 'wavelength0', wvl_spec(i), ...
%     'index_medium', 1, 'index_particle', n_current,'Nmax', params.Nmax);
%     N = params.Nmax*(params.Nmax+2);
%     T_temp = full(Tspec.data);
% 
%     T11 = T_temp(1:N, 1:N);
%     T22 = T_temp(N+1:end, N+1:end);
% 
%     for s = 1:params.Nmax
%         ll = 1 + (s-1)*(s+1);  
% 
%         b_nn(s,i) = T11(ll,ll);  % magnetic (b_n)
%         a_nn(s,i) = T22(ll,ll);  % electric (a_n)
%     end
% 
%     % NA1 = 0.31;
%     % NA2 = 0.57;
%     NA1 = params.n_medium * sin(wvl_spec(i) / pi / params.w1 / params.n_medium)
%     NA2 = params.n_medium * sin(wvl_spec(i)/ pi / params.w2 / params.n_medium)
% 
% 
%     %beam generation
%     beam1_temp = ott.BscPmGauss('NA', NA1, 'polarisation', [ 1 1i ], 'index_medium', 1, 'wavelength0', wvl_spec(i),'Nmax', params.Nmax,'power',params.p1);
%     beam2_temp = ott.BscPmGauss('lg',[1 0],'NA', NA2, 'polarisation', [ 1 1i ], 'index_medium', 1, 'wavelength0', wvl_spec(i),'Nmax', params.Nmax,'power',params.p2);
% 
%     beamspec_temp = beam1_temp - beam2_temp;
%     beamspec_temp.power =1;
%     % Incoming coefficients a, b
%     a = full(beamspec_temp.a);
%     b = full(beamspec_temp.b);
% 
%     % Scattered field  [p; q] = T * [a; b]
%     scat_spec_tmp = Tspec.data * [beamspec_temp.a; beamspec_temp.b];
%     for s=1:params.Nmax*(params.Nmax+2)
%       scatspec.p(s)=scat_spec_tmp(s); % scattered magnetic components
%       scatspec.q(s)=scat_spec_tmp(params.Nmax*(params.Nmax+2)+s); %scattered electric components
%     end
% 
%     p = full(scatspec.p).';
%     q = full(scatspec.q).';
% 
%     % Sum over azimuthal orders m for each multipole degree i
%     for j = 1:params.Nmax
%         ll  = 1 + (j-1)*(j+1);
%         idx = ll : ll + 2*j;      % 2i+1 m-values for this i
% 
%         E_sc_amp(j,i)=(q(ll+2*j-j+1)); % m=0 corresponds to Nmax_spec+1 position in the row
%         M_sc_amp(j,i)=(p(ll+2*j-j+1)); % m=0 corresponds to Nmax_spec+1 position in the row
% 
%         sc_j_M(j) = sum(p(idx));   % magnetic multipole polarizability
%         sc_j_E(j) = sum(q(idx));
% 
%         %sc_j_M(i)  =      sum(abs(pt(idx)).^2);
%         %sc_j_E(i)  =      sum(abs(qt(idx)).^2);
%         %ext_j_M = -real(sum(at(idx) .* conj(pt(idx))));
%         %ext_j_E = -real(sum(bt(idx) .* conj(qt(idx))));
%         inc_j_M(j) =      sum(abs(a(idx)).^2);
%         inc_j_E(j) =      sum(abs(b(idx)).^2);
%     end
% 
%     sc_MD(i) = sc_j_M(1);
%     sc_ED(i) = sc_j_E(1);
%     sc_MQ(i) = sc_j_M(2);
%     sc_EQ(i) = sc_j_E(2);
% 
%     inc_MD(i) = inc_j_M(1);
%     inc_ED(i) = inc_j_E(1);
%     inc_MQ(i)= inc_j_M(2);
%     inc_EQ(i) = inc_j_E(2);
% end    
% %%
% figure(24)
% hold on
% plot(wvl_spec*1e9,imag(M_sc_amp(1,:)),'r','linewidth',2)
% plot(wvl_spec*1e9,-real(M_sc_amp(2,:)),'r--','linewidth',2)
% 
% plot(wvl_spec*1e9,imag(E_sc_amp(1,:)),'b','linewidth',2)
% plot(wvl_spec*1e9,-real(E_sc_amp(2,:)),'b--','linewidth',2)
% hold off 
% title('misha amplitudes')
% legend(' MD', ' MQ',' ED', 'EQ')
% figure(60); clf
% tiledlayout(2,1,'TileSpacing','compact','Padding','compact')
% 
% nexttile
% hold on
% plot(wvl_spec, inc_MD, 'b',   'linewidth', 2)
% plot(wvl_spec, inc_ED, 'r',   'linewidth', 2)
% plot(wvl_spec, inc_MQ, 'b--', 'linewidth', 2)
% plot(wvl_spec, inc_EQ, 'r--', 'linewidth', 2)
% hold off
% xlabel('Wavelength (nm)');  ylabel('\Sigma_m |coeff|^2')
% legend('a – MD', 'b – ED','a – MQ', 'b – EQ')
% title('Incoming coefficients')
% box on;  set(gca,'fontsize',15)
% 
% nexttile
% hold on
% plot(wvl_spec, sc_MD, 'b',   'linewidth', 2)
% plot(wvl_spec, sc_ED, 'r',   'linewidth', 2)
% plot(wvl_spec, sc_MQ, 'b--', 'linewidth', 2)
% plot(wvl_spec, sc_EQ, 'r--', 'linewidth', 2)
% hold off
% xlabel('Wavelength (nm)');  ylabel('\Sigma_m |coeff|^2')
% legend('p – MD', 'q – ED','p – MQ', 'q – EQ')
% title('Scattered coefficients ')
% box on;  set(gca,'fontsize',15)
% 
% figure; clf
% hold on
% plot(wvl_spec, abs(a_nn(1,:)).^2, 'r', 'LineWidth', 2)
% plot(wvl_spec, abs(b_nn(1,:)).^2, 'b', 'LineWidth', 2)
% plot(wvl_spec, abs(a_nn(2,:)).^2, 'r--', 'LineWidth', 2)
% plot(wvl_spec, abs(b_nn(2,:)).^2, 'b--', 'LineWidth', 2)
% xlabel('Wavelength (nm)')
% ylabel('|T_{nn}|^2')
% legend('Electric dipole (a_1)', 'Magnetic dipole (b_1)','Electric quadrupole (a_2)', 'Magnetic quadrupole (b_2)')
% title('T-matrix response')

%%



%{
% Extract wavelength, n, and k
wvl_spec= ri_table.wl*1e-9;    % wavelength in m
n_csv = ri_table.n;
k_csv = ri_table.k;
k_spec = (2 * pi) ./ wvl_spec.';
% T-matrix spectrum 
Nmax_spec=40; % different maximal order for spectrum 
%I_0(1:length(wvl_spec)) = 0;

CS_scM(1:Nmax_spec, 1:length(wvl_spec))=0;
CS_scE=CS_scM;
CS_extE=CS_scM;
CS_extM=CS_scM;
%CS_scat=zeros(length(wvl_spec));
for i=1:length(wvl_spec)
    n_current = n_csv(i)+1j*k_csv(i);
    %Create a T-matrix for a sphere        
    Tspec = ott.Tmatrix.simple('sphere', R_particle, 'wavelength0', wvl_spec(i), ...
    'index_medium', params.n_medium, 'index_particle', n_current,'Nmax', Nmax_spec);

    %NA1 = params.n_medium * sin(wvl_spec(i) / pi / w1 / params.n_medium);
    %NA2 = params.n_medium * sin(wvl_spec(i)/ pi / w2 / params.n_medium);

    %beam generation
    beam1spec = ott.BscPlane(0, 0, 'polarisation', [ 0 1], 'Nmax', Nmax_spec,'index_medium', params.n_medium, 'wavelength0', wvl_spec(i));
    beamspec = beam1spec;
    beamspec.power = 0.001;
    %beam2spec = ott.BscPmGauss('NA', NA2, 'polarisation', [ 1 1i ], 'index_medium', params.n_medium, 'wavelength0', wvl_spec(i),'Nmax', Nmax_spec,'power',p2);
    

    %plotting plane wave beam
    %{
    nx= 200;
    ny =nx;
    %make ranges of the positions to be calculated
    xrange = linspace(-2.5, 2.5, nx)*params.wl_0;
    yrange = linspace(-3, 3, ny) * params.wl_0;
    [XX, YY] = meshgrid(xrange, yrange);

    % compute fields & intensity, doing only H intensity now
    xyz = [XX(:), YY(:), zeros(numel(XX),1)].';
    [E, ~] = beamspec.emFieldXyz(xyz);

    % H is size [3×N], so compute magnitude² and reshape
    Hmag2 = sum(abs(E).^2, 1);         % 1×N vector of |H|^2
    Hmag2 = reshape(Hmag2, ny, nx);   % back into ny×nx grid
    
    %--- plotting ----------------------------------------------------------
    figure;
    imagesc(xrange/params.wl_0, yrange/params.wl_0, Hmag2);
    axis xy equal tight;
    xlabel('x / \lambda_0');
    ylabel('z / \lambda_0');
    title('Magnetic Intensity |\bf{H}|^2 in the y=0 plane');
    colorbar;
    colormap hot;
    %}
    


    % Finding the scattering amplitudes with the T-matrix
    scat_spec_tmp=Tspec.data*[beamspec.a;beamspec.b];
    a=full(beamspec.a); %converting from sparse to full format
    b=full(beamspec.b);

    for s=1:Nmax_spec*(Nmax_spec+2)
      scatspec.p(s)=scat_spec_tmp(s); % scattered magnetic components
      scatspec.q(s)=scat_spec_tmp(Nmax_spec*(Nmax_spec+2)+s); %scattered electric components
    end 

    p=full(scatspec.p).'; %converting from sparse to full format
    q=full(scatspec.q).';

    for j=1:Nmax_spec
        ll=1+(j-1)*(j+1);
        CS_scM(j,i)=sum(abs(p(ll:ll+2*j)).^2);
        CS_scE(j,i)=sum(abs(q(ll:ll+2*j)).^2);
        %CS_sc each row represents a multipole
        CS_extM(j,i)=(-1)*real(sum(a(ll:ll+2*j).*conj(p(ll:ll+2*j))));
        CS_extE(j,i)=(-1)*real(sum(b(ll:ll+2*j).*conj(q(ll:ll+2*j)))); 

    end
end

% cross section 
Q_scM=sum(CS_scM,1);%./(k_spec.^2);
Q_scE=sum(CS_scE,1);%./(k_spec.^2);
Q_extM=sum(CS_extM,1);%./(k_spec.^2);
Q_extE=sum(CS_extE,1);%./(k_spec.^2);
Q_absE = Q_extE - Q_scE;
Q_absM = Q_extM - Q_scM;
Q_sc=Q_scM+Q_scE;
Q_ext=Q_extM+Q_extE;
Q_abs = Q_absE+Q_absM;
Cs_abs_tot_wl = ((CS_extE(1,:)+CS_extM(1,:)+CS_extM(2,:)+CS_extE(2,:))./(1.^2)...
-(CS_scM(1,:)+CS_scM(2,:)+CS_scE(1,:)+CS_scE(2,:))./(1.^2))./(k_spec.^2);

%%

figure(2)

hold on 

plot(wvl_spec*1e9,Q_scM,'r','linewidth',2)
plot(wvl_spec*1e9,Q_scE,'b','linewidth',2)
plot(wvl_spec*1e9,Q_sc,'k','linewidth',2)
plot(wvl_spec*1e9,Q_ext,'k-o','linewidth',2)

hold off
xlabel('Wavelength, nm')
ylabel('Efficiency')
legend('Electric scatt','Magnetic scatt', 'Total scatt', 'Total ext')
title('Scattering and Extinction cross sections')
box on
set(gca,'fontsize',15)

figure(3)
plot(wvl_spec*1e9,Cs_abs_tot_wl,'r','linewidth',2)
xlabel('Wavelength, nm')
ylabel('Absorption cross section')
title('Absorption cross section')
disp(3)
%}
  

%% Force calculation


% Z-sliceof Z-force;
%zmin=-2*params.wl_0; %minimal value of z-slice
%zmax=2*params.wl_0; %maximal value of z-slice

% --- CARTESIAN force computation ------

% Create the grid of points we want to view
nz_cart = 1e4; % Should be large (~1e4) for small particles!!
z_cart = linspace(-2, 2, nz_cart+2)*params.wl_0; % +2 to make the force array of nz length (derivatives)
% dz=z_cart(2)-z_cart(1);

% % Calculating derivatives
% dx=dz; % required for x- and y- derivatives calculation
% dy=dz;
% x_cart=-dx:dx:dx;
% y_cart=-dy:dy:dy;
% xyz=[0 0 0];
% 
% %Generating the Grid in the proper form to use in beam-function
% for i=1:length(x_cart)
%     for j=1:length(y_cart)
%         tmp=[x_cart(i)*ones(nz_cart+2,1) y_cart(j)*ones(nz_cart+2,1) z_cart'];
%         xyz=[xyz;tmp];
%     end 
% end 
% ind_xy0=(nz_cart+2)*3+nz_cart+2+1;
% xyz_cart=xyz(2:end,:);
% 
% z_cart=z_cart(1:nz_cart); %cut it to nz_cart length for future convenience
% 
% 
% % Generate field of the beam 
% 
% beam.basis = 'regular'; %
% [Ecart, Hcart] = beam.emFieldXyz(xyz_cart.');
% 
% % Normalization to converge OTT and Cartesian Multipoles. 
% 
% % Currently this normalization is not used....
% %Ecart=Ecart/max(max(abs(Ecart)))*E0; % Normalization to converge OTT and Cartesian Multipoles. Dimensionality in SI ??
% %Hcart=Hcart/max(max(abs(Hcart)))/c*E0; % Dimensionality in SI ??
% Hcart=Hcart/params.c;
% 
% % Fields at at x=0 y=0
% 
% %Ecart_xy0=Ecart(:,ind_xy0:ind_xy0+nz_cart+1); % E and H fields at x=0,y=0 and var z
% %Hcart_xy0=Hcart(:,ind_xy0:ind_xy0+nz_cart+1);
% 
% % z-derivatives of field  at x=0 y=0
% 
% dEcart_z=diff(Ecart(:,ind_xy0:ind_xy0+nz_cart+1),1,2)./dz; % first z-derivative of the field 
% %d2Ecart_zz=diff(Ecart(:,ind_xy0:ind_xy0+nz_cart+1),2,2)./dz^2; % second zz-derivative of the field 
% dHcart_z=diff(Hcart(:,ind_xy0:ind_xy0+nz_cart+1),1,2)./dz; % first z-derivative of the field 
% %d2Hcart_zz=diff(Hcart(:,ind_xy0:ind_xy0+nz_cart+1),2,2)./dz^2; % second z-derivative of the field 
% 
% %left x-derivative at y=0 for var z
% 
% indx2=nz_cart+2+1+3*(nz_cart+2); %indecies of x=0
% indx1=nz_cart+2+1; %indecies of x=-dx
% 
% dEcart_x=(Ecart(:,indx2+(0:nz_cart+1))-Ecart(:,indx1+(0:nz_cart+1)))/dx;
% dHcart_x=(Hcart(:,indx2+(0:nz_cart+1))-Hcart(:,indx1+(0:nz_cart+1)))/dx;
% 
% %left y-derivative at x=0 for var z
% 
% indy2=indx2;
% indy1=indy2-nz_cart-2;
% 
% dEcart_y=(Ecart(:,indy2+(0:nz_cart+1))-Ecart(:,indy1+(0:nz_cart+1)))/dy;
% dHcart_y=(Hcart(:,indy2+(0:nz_cart+1))-Hcart(:,indy1+(0:nz_cart+1)))/dy;
% 
% %% CARTESIAN MULTIPOLES COMPUTATION
% %% Dipole moments
% 
% %ED=alpha_E* Ecart_xy0;
% %MD=alpha_M*Hcart_xy0;
% 
% %% Quadrupole components computations
% % Now we can compute all the Quadrupole moments!
% % Electric 
% QExx=alpha_QE*2*dEcart_x(1,1:nz_cart);
% QExy=alpha_QE*(dEcart_y(1,1:nz_cart)+dEcart_x(2,1:nz_cart));
% QExz=alpha_QE*(dEcart_z(1,1:nz_cart)+dEcart_x(3,1:nz_cart));
% 
% QEyy=alpha_QE*2*dEcart_y(2,1:nz_cart);
% %QEyx=QExy;
% QEyz=alpha_QE*(dEcart_z(2,1:nz_cart)+dEcart_y(3,1:nz_cart));
% 
% QEzz=alpha_QE*2*dEcart_z(3,1:nz_cart);
% %QEzx=QExz;
% %QEzy=QEyz;
% 
% % Magnetic
% QMxx=alpha_QM*2*dHcart_x(1,1:nz_cart);
% QMxy=alpha_QM*(dHcart_y(1,1:nz_cart)+dHcart_x(2,1:nz_cart));
% QMxz=alpha_QM*(dHcart_z(1,1:nz_cart)+dHcart_x(3,1:nz_cart));
% 
% QMyy=alpha_QM*2*dHcart_y(2,1:nz_cart);
% %QMyx=QMxy;
% QMyz=alpha_QM*(dHcart_z(2,1:nz_cart)+dHcart_y(3,1:nz_cart));
% 
% QMzz=alpha_QM*2*dHcart_z(3,1:nz_cart);
% %QMzx=QMxz;
% %QMzy=QMyz;
% 
% QM{1}=QMxx;QM{2}=QMyy;QM{3}=QMzz;
% QM{4}=QMxy;QM{5}=QMxz;QM{6}=QMyz;
% 
% QE{1}=QExx;QE{2}=QEyy;QE{3}=QEzz;
% QE{4}=QExy;QE{5}=QExz;QE{6}=QEyz;
% 
% % Norm of the QM moment 
% % QE=[norm(QExx) norm(QExy) norm(QExz);
% %     norm(QEyx) norm(QEyy) norm(QEyz);
% %     norm(QEzx) norm(QEzy) norm(QEzz)];
% % 
% % QM=[norm(QMxx) norm(QMxy) norm(QMxz);
% %     norm(QMyx) norm(QMyy) norm(QMyz);
% %     norm(QMzx) norm(QMzy) norm(QMzz)];
% 
% 
% QEnorm(1:length(z_cart))=0;
% QMnorm(1:length(z_cart))=0;
% 
% for j=1:3
%     QEnorm=QEnorm+abs(QE{j}).^2;
%     QMnorm=QMnorm+abs(QM{j}).^2;
% end 
% for j=3:6
%     QEnorm=QEnorm+2*abs(QE{j}).^2;
%     QMnorm=QMnorm+2*abs(QM{j}).^2;
% end 
% 
% % plotting Q-components
% if params.Qmoments_plot_flag==1
% 
%     figure(11)
%     hold on 
%     plot(z_cart,QExx,'r','linewidth',2)
%     plot(z_cart,QExy,'r--','linewidth',2)
%     plot(z_cart,QExz,'r-.','linewidth',2)
%     plot(z_cart,QEyy,'b','linewidth',2)
%     plot(z_cart,QEyz,'b--.','linewidth',2)
%     plot(z_cart,QEzz,'k','linewidth',2)
%     legend('QExx','QExy','QExz','QEyy','QEyz','QEzz')
%     box on
%     hold off
% 
%     % Norm of the QE moment 
%     %QE;
% 
%     % Norm of the QM moment 
%     %QM;
% end 
%% Cartesian multipoles scattering cross-section (efficiency)
% S0=pi*R_particle.^2.*p0;   
% S_ED=k.^4/(6*pi*params.eps_0^2* E0^2).*abs(ED).^2./S0; % ED
% S_MD=k.^4*params.mu_0/(6*pi*params.eps_0* E0^2).*abs(MD).^2./S0; % MD
% S_EQ=k.^6/(720*pi*params.eps_0^2* E0^2).*QEnorm./S0; % EQuadrupole
% S_MQ=k.^6*params.mu_0/(80*9*pi*params.eps_0* E0^2).*QMnorm./S0; % MQuadrupole

 

%% computing Forces
% Computing the dipole force 
% [FzED, FzMD, FzEMrec]=D_Force_z_Cart(k,alpha_E,alpha_M,Ecart_xy0,dEcart_z, Hcart_xy0, dHcart_z,params); 
% 
% % cutting the arrays to nz-length 
% FzED=FzED(1:end-1);
% FzMD=FzMD(1:end-1);
% FzEMrec=FzEMrec(1:end-2);
% 
% Fz_cart=FzED+FzMD+FzEMrec;  % all-dipole components
 
% The force from a plane wave in vacuum on the same particle
%normF=0.5*eps_0*abs(E0)^2*k*imag(alpha_E);

%% --- OTT force computation ----- 
%Generating the field
nz_ott=500; 
range_ott = linspace(-2, 2, nz_ott+2)*params.wl_0; % +2 to make the force array of nz length (derivatives)

z_ott = [zeros(size(range_ott(:)))  zeros(size(range_ott(:)))  range_ott(:)].';
Fottz =F0*ott.forcetorque(beam,T, 'position', z_ott); % F0 - dimensional constant, SI units. See preamble

Fottz_comp = Fottz + params.bias_force;

mid_idx_zeq = ceil(length(range_ott)/2);   % index closest to z = 0
z_ind_F0_neg_comp = find(diff(Fottz_comp(3,:) < 0) == 1) %positive to negative force
if ~isempty(z_ind_F0_neg_comp)%neg for dark
    [~, closestZ_comp] = min(abs(z_ind_F0_neg_comp - mid_idx_zeq)); % crossing nearest z = 0
    z_eq_comp = range_ott(z_ind_F0_neg_comp(closestZ_comp));
else
    z_eq_comp = 0;
end

x_ott_comp = [range_ott(:)  zeros(size(range_ott(:)))  z_eq_comp*ones(size(range_ott(:)))].';
y_ott_comp = [zeros(size(range_ott(:)))  range_ott(:)  z_eq_comp*ones(size(range_ott(:)))].';
beam.basis = 'regular'; %

Fottx_comp =F0*ott.forcetorque(beam,T, 'position', x_ott_comp); % F0 - dimensional constant, SI units. See preamble
Fotty_comp =F0*ott.forcetorque(beam,T, 'position', y_ott_comp); % F0 - dimensional constant, SI units. See preamble
    
%for x and y find only crossing close to zero
mid_idx = ceil(length(z_ott)/2);
win = 10;             % search windo
N = numel(Fottx_comp(1,:));
idxRange = max(1, mid_idx-win) : min(N, mid_idx+win);

% X force: look only near the center
Fx_comp = Fottx_comp(1,idxRange);
x_ind_local_comp = find(diff(sign(Fx_comp)) < 0); % positive -> negative
x_ind_F0_neg_comp = idxRange(x_ind_local_comp); % global indices


if ~isempty(x_ind_F0_neg_comp)%neg for dark
    [Tx_comp, Ty_comp, Tz_comp] = trap_depth(params, ...
                               Fottx_comp(1,:), Fotty_comp(2,:), ...
                               Fottz_comp(3,:), range_ott);
    depths_comp = [Tx_comp, Ty_comp, Tz_comp];
    fprintf("Trap depths compensated: X=%.3f, Y=%.3f, Z=%.3f kBT\n", Tx_comp, Ty_comp, Tz_comp);
else
    depths_comp = [0, 0, 0];
end

mid_idx_zeq2 = ceil(length(range_ott)/2);   % index closest to z = 0
z_ind_F0_neg = find(diff(Fottz(3,:) < 0) == 1) %positive to negative force
if ~isempty(z_ind_F0_neg)%neg for dark
    [~, closestZ] = min(abs(z_ind_F0_neg - mid_idx_zeq2)); % crossing nearest z = 0
    z_eq = range_ott(z_ind_F0_neg(closestZ));
else
    z_eq = 0;
end



x_ott = [range_ott(:)  zeros(size(range_ott(:)))  z_eq*ones(size(range_ott(:)))].';
y_ott = [zeros(size(range_ott(:)))  range_ott(:)  z_eq*ones(size(range_ott(:)))].';
beam.basis = 'regular'; %




Fottx =F0*ott.forcetorque(beam,T, 'position', x_ott); % F0 - dimensional constant, SI units. See preamble
Fotty =F0*ott.forcetorque(beam,T, 'position', y_ott); % F0 - dimensional constant, SI units. See preamble
    
%for x and y find only crossing close to zero
mid_idx = ceil(length(z_ott)/2);
win = 10;             % search windo
N = numel(Fottx(1,:));
idxRange = max(1, mid_idx-win) : min(N, mid_idx+win);

% X force: look only near the center
Fx = Fottx(1,idxRange);
x_ind_local = find(diff(sign(Fx)) < 0); % positive -> negative
x_ind_F0_neg = idxRange(x_ind_local); % global indices

if ~isempty(x_ind_F0_neg)
    [Tx, Ty, Tz] = trap_depth(params, ...
                               Fottx(1,:), Fotty(2,:), ...
                               Fottz(3,:), range_ott);
    depths = [Tx, Ty, Tz];
    fprintf("Trap depths: X=%.3f, Y=%.3f, Z=%.3f kBT\n", Tx, Ty, Tz);
else
    depths = [0, 0, 0];
end


%% plotting the cartesian and OTT force comparison 

if params.force_plot_flag==1
    
    Fott_ED =F0*ott.forcetorque(beam,T_ED, 'position', z_ott); % F0 - dimensional constant, SI units. See preamble
    Fott_MD =F0*ott.forcetorque(beam,T_MD, 'position', z_ott); % F0 - dimensional constant, SI units. See preamble
    Fott_D =F0*ott.forcetorque(beam,T_D, 'position', z_ott); % F0 - dimensional constant, SI units. See preamble
    
    Fott_EQ =F0*ott.forcetorque(beam,T_EQ, 'position', z_ott); % F0 - dimensional constant, SI units. See preamble
    Fott_MQ =F0*ott.forcetorque(beam,T_MQ, 'position', z_ott); % F0 - dimensional constant, SI units. See preamble
    Fott_Q =F0*ott.forcetorque(beam,T_Q, 'position', z_ott); % F0 - dimensional constant, SI units. See preamble
    % figure(20)
    % %Cartesian force
    % subplot(3,1,1) 
    % title('Cartesian force')
    % hold on  
    % plot(z_cart/params.wl_0,FzED,'r','linewidth',2);
    % plot(z_cart/params.wl_0,FzMD,'b','linewidth',2);
    % plot(z_cart/params.wl_0,FzEMrec,'g','linewidth',2);
    % plot(z_cart/params.wl_0,Fz_cart,'k','linewidth',2);
    % xlabel('Distance z/\lambda_0')
    % ylabel('Force Fz, N')
    % legend('Electric Dipole Force','Magnetic Dipole Force','Interference term','Total Dipole')
    % hold off
    % set(gca,'Fontsize',15)
    % 
    %OTT force
    figure() 
    title('OTT force')
    hold on  
    plot(range_ott/params.wl_0,Fott_ED(3,:),'r--','linewidth',2);
    plot(range_ott/params.wl_0,Fott_MD(3,:),'r:','linewidth',2);
    plot(range_ott/params.wl_0,Fott_D(3,:),'r','linewidth',2);
    plot(range_ott/params.wl_0,Fott_EQ(3,:),'b--','linewidth',2);
    plot(range_ott/params.wl_0,Fott_MQ(3,:),'b:','linewidth',2);
    plot(range_ott/params.wl_0,Fott_Q(3,:),'b','linewidth',2); 
    %plot(range_ott/params.wl_0,zeros(size(range_ott)),'k','linewidth',2)
    hold off
    xlabel('Distance z/\lambda_0')
    ylabel('Force Fz, N')
    legend('ED ','MD','Total Dipole','EQ','MQ','Total Quadrupole')

    set(gca,'Fontsize',24)

    % subplot(3,1,3) 
    % title('XYforce')
    % hold on  
    % plot(range_ott/params.wl_0,Fottx(1,:)/max(abs(Fottx(1,:))),'r','linewidth',2);
    % %plot(range_ott/params.wl_0,Fotty(2,:),'b','linewidth',2);
    % xlabel('Distance x/\lambda_0')
    % ylabel('Force Fz, N')
    % legend('x','y')
    % hold off
    % set(gca,'Fontsize',15)
    
    %Cartesian VS OTT force
    % subplot(3,1,3) 
    % title('OTT force')
    % hold on  
    % plot(z_cart/params.wl_0,Fz_cart/max(abs(Fz_cart)),'r','linewidth',2);
    % plot(range_ott/params.wl_0,Fott_D(3,:)/max(abs(Fott_D(3,:))),'bo','linewidth',2);
    % xlabel('Distance z/\lambda_0')
    % ylabel('Force Fz, N')
    % legend('Cartesian Dipole Force','OTT dipole Force')
    % hold off
    % set(gca,'Fontsize',15)
end 


%% Calculating scattering coeff with ott 
% Idea: translate the beam at each z position and then extract new a,b and
% p,q to calculate the scatt coeff at that point, save them.

x = linspace(-2, 2, nz_ott+2) * params.wl_0;
Nrepl = numel(replacements);
nx = numel(x);

% normalization / area
%k = 2*pi / params.wl_0;
%area = R_particle^2 * pi;  

% Preallocate output arrays: Nrepl rows × nx columns
Cs_scMDfull = zeros(Nrepl, nx);
Cs_scEDfull = zeros(Nrepl, nx);
Cs_scMQfull = zeros(Nrepl, nx);
Cs_scEQfull = zeros(Nrepl, nx);

Cs_extMDfull = zeros(Nrepl, nx);
Cs_extEDfull = zeros(Nrepl, nx);
Cs_extMQfull = zeros(Nrepl, nx);
Cs_extEQfull = zeros(Nrepl, nx);

% Incoming beam coefficients 
inc_MDfull = zeros(Nrepl, nx);   % |b|^2 summed, dipole
inc_EDfull = zeros(Nrepl, nx);   % |a|^2 summed, dipole
inc_MQfull = zeros(Nrepl, nx);   % |b|^2 summed, quadrupole
inc_EQfull = zeros(Nrepl, nx);   % |a|^2 summed, quadrupole

abstot = zeros(Nrepl, nx);

Cs_abs_MD = zeros(Nrepl, nx);
Cs_abs_ED = zeros(Nrepl, nx);
Cs_abs_MQ = zeros(Nrepl, nx);
Cs_abs_EQ = zeros(Nrepl, nx);

for r = 1:Nrepl

    % Construct refractive index for this run (use r-th replacement)
    n_particle_mod = real(params.n_particle) + 1i * replacements(r);
  
    % Build T-matrix
    Tsc = ott.Tmatrix.simple('sphere', R_particle, 'wavelength0', params.wl_0, ...
        'index_medium', params.n_medium, 'index_particle', n_particle_mod, ...
        'Nmax', params.Nmax);

    % Preallocate tCS arrays for this run: (multipole index) x (z positions)
    tCS_scE = zeros(params.Nmax, nx);
    tCS_scM = zeros(params.Nmax, nx);
    tCS_extE = zeros(params.Nmax, nx);
    tCS_extM = zeros(params.Nmax, nx);
    tCS_incE = zeros(params.Nmax, nx);   % |b_j|^2 per multipole order
    tCS_incM = zeros(params.Nmax, nx);   % |a_j|^2 per multipole order

    for n = 1:nx
        tbeam = beam.translateXyz([0; 0; x(n)]);
        scat_t = Tsc.data * [tbeam.a; tbeam.b];

        at = full(tbeam.a); 
        bt = full(tbeam.b);

        for s = 1:params.Nmax*(params.Nmax+2)
            scatt.p(s) = scat_t(s); 
            scatt.q(s) = scat_t(params.Nmax*(params.Nmax+2) + s); 
        end

        pt = full(scatt.p).';
        qt = full(scatt.q).';

        for j = 1:params.Nmax
            ll = 1 + (j-1)*(j+1);
            %a,p are magnetic; b,q are electric
            tCS_scE(j, n)  = sum(abs(qt(ll:ll+2*j)).^2);
            tCS_scM(j, n)  = sum(abs(pt(ll:ll+2*j)).^2);

            tCS_extM(j, n) = -1*real(sum(at(ll:ll+2*j) .* conj(pt(ll:ll+2*j))));
            tCS_extE(j, n) = -1*real(sum(bt(ll:ll+2*j) .* conj(qt(ll:ll+2*j))));
            
            tCS_incM(j, n) = sum(abs(at(ll:ll+2*j)).^2);   % |a_j|^2
            tCS_incE(j, n) = sum(abs(bt(ll:ll+2*j)).^2);   % |b_j|^2
        end
    end

    % store the desired multipoles (row r = this replacement, columns = z positions)
    
    Cs_scMDfull(r, :) = tCS_scM(1, :);
    Cs_scEDfull(r, :) = tCS_scE(1, :);
    Cs_scMQfull(r, :) = tCS_scM(2, :);
    Cs_scEQfull(r, :) = tCS_scE(2, :);

    Cs_extMDfull(r, :) = tCS_extM(1, :);
    Cs_extEDfull(r, :) = tCS_extE(1, :);
    Cs_extMQfull(r, :) = tCS_extM(2, :);
    Cs_extEQfull(r, :) = tCS_extE(2, :);

    % total absorption (vector across z positions) - store as row
    abstot(r, :) = sum(tCS_extE,1)  + sum(tCS_extM,1)  ...
                   - sum(tCS_scE,1)  - sum(tCS_scM,1);

    % absorption per multipole (row-wise)
    Cs_abs_MD(r, :) = Cs_extMDfull(r, :) - Cs_scMDfull(r, :);
    Cs_abs_ED(r, :) = Cs_extEDfull(r, :) - Cs_scEDfull(r, :);
    Cs_abs_MQ(r, :) = Cs_extMQfull(r, :) - Cs_scMQfull(r, :);
    Cs_abs_EQ(r, :) = Cs_extEQfull(r, :) - Cs_scEQfull(r, :);

    inc_MDfull(r, :) = tCS_incM(1, :);
    inc_EDfull(r, :) = tCS_incE(1, :);
    inc_MQfull(r, :) = tCS_incM(2, :);
    inc_EQfull(r, :) = tCS_incE(2, :);

end



% %% ── Figure 41: Side-by-side comparison  (incoming vs scattered) ─────────
% figure(41); clf
% tiledlayout(2,1, 'TileSpacing','compact','Padding','compact')
% 
% 
% nexttile
% hold on
% %plot(x, 1i*6*pi*inc_aMDfull(1,:)/k^3, 'b',  'linewidth', 2)
% %plot(x, 1i*6*pi*inc_bEDfull(1,:)/k^3, 'r',  'linewidth', 2)
% %plot(x, 1i*40*pi*inc_aMQfull(1,:)/k^5, 'b--',  'linewidth', 2)
% %plot(x, 1i*40*pi*inc_bEQfull(1,:)/k^5, 'r--',  'linewidth', 2)
% plot(x, inc_MDfull(1,:), 'b',  'linewidth', 2)
% plot(x, inc_EDfull(1,:), 'r',  'linewidth', 2)
% plot(x, inc_MQfull(1,:), 'b--',  'linewidth', 2)
% plot(x, inc_EQfull(1,:), 'r--',  'linewidth', 2)
% hold off
% xlabel('displacement (m)'); ylabel('\Sigmam |coeff|^2')
% title('Incoming coefficients')
% legend('mag dipole ',' elec dipole',' mag quad','elec quad')
% box on; set(gca,'fontsize',13)
% 
% 
% nexttile
% hold on
% 
% plot(x, Cs_scMDfull(1,:), 'b--','linewidth', 2)
% plot(x, Cs_scEDfull(1,:), 'r--','linewidth', 2)
% plot(x, Cs_scMQfull(1,:), 'b','linewidth', 2)
% plot(x, Cs_scEQfull(1,:), 'r','linewidth', 2)
% hold off
% xlabel('displacement (m)'); ylabel('\Sigmam |coeff|^2')
% legend(' mag dipole','elec dipole','mag quad','elec quad')
% title('Scattered coefficients')
% box on; set(gca,'fontsize',13)
% 
% 
% 
% figure(38)
% hold on 
% %{
% plot(wvl_spec*1e9,Q_ext,'r','linewidth',2)
% plot(wvl_spec*1e9,Q_sc,'k','linewidth',2)
% plot(wvl_spec*1e9,Q_ext-Q_sc,'b','linewidth',2)
% %}
% plot(x,Cs_scMDfull(1,:),'r','linewidth',2)
% plot(x,Cs_extMDfull(1,:),'k','linewidth',2)
% plot(x,abstot(1,:),'b','linewidth',2)
% hold off
% xlabel('displacement m')
% ylabel('Efficiency')
% legend('sc','ext', 'abs')
% title('SPHERICAL (Scatt+Extin)')
% box on
% set(gca,'fontsize',15)




disp('prineth one particle radius')






end 




%% --------APPENDIX: FUNCTIONS-------------------------------

function [alpha_E,alpha_M,alpha_QE,alpha_QM]=Alpha(R_particle, params)
% Dimensional parameter of size
 x = 2 * pi./ params.wl_0 * params.n_medium * R_particle;
 k=2*pi./params.wl_0;

 % Mie coefficients 
 
[a1] = An(1, 1, 1, params.n_medium, params.n_particle, R_particle, params.wl_0);
[b1] = Bn(1, 1, 1, params.n_medium, params.n_particle, R_particle, params.wl_0);
[a2] = An(2, 1, 1, params.n_medium, params.n_particle, R_particle, params.wl_0);
[b2] = Bn(2, 1, 1, params.n_medium, params.n_particle, R_particle, params.wl_0);

% multipolar polarizabilities
alpha_E = 1i * 6 * pi./ k.^3.* a1 *params.eps_0;
alpha_M = 1i * 6 * pi./ k.^3.* b1/params.mu_0;
alpha_QE = 1i * 40 * pi./ k.^5.* a2*params.eps_0;
alpha_QM = 1i * 40 * pi./ k.^5.* b2/params.mu_0;

end
                                
function [FzED, FzMD, FzEMDrec]=D_Force_z_Cart(k,alpha_E,alpha_M,E,dE, H, dH,params)
Fz_num_ED = 1/2 .* real(alpha_E  .* sum(E(:,1:end-1) .* conj(dE),1)); % ED component
Fz_num_MD = 1/2 .* real(alpha_M .* sum((H(:,1:end-1) .* conj(dH)),1)); % MD component

Sz=E(1,1:end).*conj(H(2,1:end))-E(2,1:end).*conj(H(1,1:end)); %Poynting vector
Fz_rec= - k^4 / 12 / pi /params.eps_0 / params.c * real(  alpha_E .* conj(alpha_M)  .*Sz); %ED-MD component

FzED=Fz_num_ED;        
FzMD=Fz_num_MD;  
FzEMDrec=Fz_rec;
end 


%function [FzEQ, FzMQ, FzEMQrec]=Q_Force_z_Cart(k,alpha_E,alpha_M,alpha_QE,alphaQM,E,dE, dE2, H, dH, dH2)

% Fz_num_EQ = 1/8 .* real(alpha_QE * eps_0) .* real(first_diff_E_total(1:end-1) .* conj(second_diff_E_total));
% Fz_num_MQ = 1/8 .* real(alpha_QM / mu_0) .* real(first_diff_B_total(1:end-1) .* conj(second_diff_B_total));
% 
% F_scat_num_ED = 1/2 .* imag(alpha_E * eps_0) .* imag(E_slice_total(1:end-1) .* conj(first_diff_E_total));
% F_scat_num_MD = 1/2 .* imag(alpha_M/mu_0) .* imag(B_slice_total(1:end-1) .* conj(first_diff_B_total));
% 
% F_scat_num_EQ = 1/8 .* imag(alpha_QE * eps_0) .* imag(first_diff_E_total(1:end-1) .* conj(second_diff_E_total));
% F_scat_num_MQ = 1/8 .* imag(alpha_QM / mu_0) .* imag(first_diff_B_total(1:end-1) .* conj(second_diff_B_total));
% 
% 
% 
% F_recoil_2 = -k^5 / 80 / pi / eps_0 * imag(first_diff_E_total .* conj(E_slice_total(1:end-1)) .* ...
%     eps_0 .* alpha_E .* eps_0 .* alpha_QE);
% 
% F_recoil_3 = -k^5 / 80 / pi / eps_0 /c^2 * imag(first_diff_B_total .* conj(B_slice_total(1:end-1)) ./ ...
%     mu_0 .* alpha_M ./ mu_0 .* alpha_QM);
% 
% F_recoil_4 = -k^6 / 240 / pi/ eps_0/c/4 *real(first_diff_E_total.*conj(first_diff_B_total) .* ...
%     eps_0 / mu_0 * alpha_QE * alpha_QM);
%end 
%%
function beamVisualisation(beam,plane, wl_0)


nx = 80;
ny = 80;
if strcmp(plane, 'rad')

    % Create the grid of points we want to view
    disp(2)
    xrange = linspace(-2, 2, nx)*wl_0;
    yrange = linspace(-2, 2, ny)*wl_0;
    [xx, yy] = meshgrid(xrange, yrange);
    xyz = [xx(:) yy(:) zeros(size(xx(:)))].';

    % Calculate the E and H near-fields
    % For this we need to use the regular VSWF basis (finite at origin)
    % For a scattering particle, we could also choose to visulise the
    % scattered field or the total field
    beam.basis = 'regular';
    [E, H] = beam.emFieldXyz(xyz);

    %{
    Et=E;
    % Calculate the intensity of the E field
    Ei=reshape(sqrt(sum(real(E).^2,1)),[nx,ny]);
    % Calculate the intensity of the Ez field
    Ei_z=reshape(real(E(3,:)),[nx,ny]);
    Ei_y=reshape(real(E(2,:)),[nx,ny]);
    Ei_x=reshape(real(E(1,:)),[nx,ny]);

    % Calculate the phase at the focal plane
    Ep = reshape(angle(E(3, :)),[nx,ny]);
    %}
    % Calculate the radiance
    I_E=reshape(sum(abs(E).^2,1),[nx,ny]);
    
    %{
    % Calculate the intensity of the H field
    Hi=reshape(sqrt(sum(real(H).^2,1)),[nx,ny]);
    % Calculate the intensity of the Ez field
    Hi_z=reshape(real(H(3,:)),[nx,ny]);
    Hi_y=reshape(real(H(2,:)),[nx,ny]);
    Hi_x=reshape(real(H(1,:)),[nx,ny]);

    % Calculate the phase at the focal plane
    Hp = reshape(angle(H(3, :)),[nx,ny]);
    %}
    % Calculate the radiance
    I_H=reshape(sum(abs(H).^2,1),[nx,ny]);

    % The fields we calculate above are only valid outside the
    % particle.  We could do a second scattering calculation to determine
    % the fields inside the particle
    


    figure(1);
%{
    subplot(2, 3, 1);
    %imagesc(xrange, yrange, Ei);
    imagesc(xrange/params.wl_0, zrange/params.wl_0, Ei_x);
    axis image;
    title('E_X intensity');
    xlabel('X [\lambda_0]'); ylabel('Y [\lambda_0]');
    axis equal
    colorbar

    subplot(2, 3, 2);
    imagesc(xrange/params.wl_0, yrange/params.wl_0, Ei_y);
    axis image;
    title('E_Y intensity');
    xlabel('X [\lambda_0]'); ylabel('Y [\lambda_0]');
    axis equal
    colorbar

    subplot(2, 3, 3);
    imagesc(xrange/params.wl_0, yrange/params.wl_0, Ei_z);
    axis image;
    title('E_Z intensity');
    xlabel('X [\lambda_0]'); ylabel('Y [\lambda_0]');
    axis equal
    colorbar
    %}
    subplot(1, 2, 1);
    imagesc(xrange, yrange, I_E);
    axis image;
    title('E-intensity');
    xlabel('X [\lambda_0]'); ylabel('Y [\lambda_0]');
    set(gcf, 'Name','Focal plane','NumberTitle','off');
    axis equal
    colorbar
    
    subplot(1, 2, 2);
    imagesc(xrange, yrange, I_H);
    axis image;
    title('H-intensity');
    xlabel('X [\lambda_0]'); ylabel('Y [\lambda_0]');
    set(gcf, 'Name','Focal plane','NumberTitle','off');
    axis equal
    colorbar
elseif strcmp(plane, 'axi')
    %{
    sbeam = T * beam;
    figure(5);
    subplot(1, 2, 1);
    beam.basis = 'incoming';
    beam.visualise('axis', 'y', 'range', [1,1]*2e-3)
    title('scat');

    subplot(1, 2, 2);
    tbeam = sbeam.totalField(beam);
    tbeam.basis = 'regular';
    tbeam.visualise('axis', 'z', 'range', [1,1]*2e-6)
    title('Total field');
    %}
    % Create the grid of points we want to view
   
    yrange = linspace(-2, 2, nx).*wl_0;
    zrange = linspace(-2, 2, ny).*wl_0;
    [xx, zz] = meshgrid(yrange, zrange);
    xxz = [xx(:)  zeros(size(xx(:)))  zz(:)].';

    yyz = [zeros(size(xx(:))) xx(:) zz(:)].';

    % Calculate the E and H near-fields
    % For this we need to use the regular VSWF basis (finite at origin)
    % For a scattering particle, we could also choose to visulise the
    % scattered field or the total field
    beam.basis = 'regular';
    [Exz, Hxz] = beam.emFieldXyz(xxz);
    [Eyz, Hyz] = beam.emFieldXyz(yyz);
%{
    Et=E;
    % Calculate the intensity of the E field
    Ei=reshape(sqrt(sum(real(E).^2,1)),[nx,ny]);
    % Calculate the intensity of the Ez field
    Ei_z=reshape(real(E(3,:)),[nx,ny]);
    Ei_y=reshape(real(E(2,:)),[nx,ny]);
    Ei_x=reshape(real(E(1,:)),[nx,ny]);

    % Calculate the phase at the focal plane
    Ep = reshape(angle(E(3, :)),[nx,ny]);
%}
    % Calculate the radiance
    I_Exz=reshape(sum(abs(Exz).^2,1),[nx,ny]);
    I_Eyz=reshape(sum(abs(Eyz).^2,1),[nx,ny]);

    [minIntensity, linearIndex] = min(I_Exz(:));

    % Convert the linear index to row and column indices
    [row, col] = ind2sub(size(I_Exz), linearIndex);

    % Display the results
    disp(['Minimum intensity value: ', num2str(minIntensity)]);
    disp(['Location (x, z): (', num2str(yrange(col)), ', ', num2str(zrange(row)), ')']);
    %{
     % Calculate the intensity of the H field
    Hi=reshape(sqrt(sum(real(H).^2,1)),[nx,ny]);
    % Calculate the intensity of the Ez field
    Hi_z=reshape(real(H(3,:)),[nx,ny]);
    Hi_y=reshape(real(H(2,:)),[nx,ny]);
    Hi_x=reshape(real(H(1,:)),[nx,ny]);

    % Calculate the phase at the focal plane
    Hp = reshape(angle(H(3, :)),[nx,ny]);
%}
    % Calculate the radiance
    I_Hxz=reshape(sum(abs(Hxz).^2,1),[nx,ny]);
    I_Hyz=reshape(sum(abs(Hyz).^2,1),[nx,ny]);

    % The fields we calculate above are only valid outside the
    % particle.  We could do a second scattering calculation to determine
    % the fields inside the particle


    figure(1);
    
    %{
    subplot(2, 3, 1);
    %imagesc(xrange, yrange, Ei);
    imagesc(xrange/params.wl_0, zrange/params.wl_0, Ei_x);
    axis image;
    title('E_X intensity');
    xlabel('X [\lambda_0]'); ylabel('Z [\lambda_0]');
    axis equal
    colorbar

    subplot(2, 3, 2);
    imagesc(xrange/params.wl_0, zrange/params.wl_0, Ei_y);
    axis image;
    title('E_Y intensity');
    xlabel('X [\lambda_0]'); ylabel('Z [\lambda_0]');
    axis equal
    colorbar

    subplot(2, 3, 3);
    imagesc(xrange/params.wl_0, zrange/params.wl_0, Ei_z);
    axis image;
    title('E_Z intensity');
    xlabel('X [\lambda_0]'); ylabel('Z [\lambda_0]');
    axis equal
    colorbar
    %}
    subplot(2, 2, 1);
    imagesc(yrange, zrange, I_Exz);
    axis image;
    title('E-intensity');
    xlabel('X [\lambda_0]'); ylabel('Z [\lambda_0]');
    set(gcf, 'Name','Focal plane','NumberTitle','off');
    axis equal
    colorbar
    
    subplot(2, 2, 2);
    imagesc(yrange, zrange, I_Hxz);
    axis image;
    title('H-intensity');
    xlabel('X [\lambda_0]'); ylabel('Z [\lambda_0]');
    set(gcf, 'Name','Focal plane','NumberTitle','off');
    axis equal
    colorbar

    subplot(2, 2, 3);
    imagesc(yrange, zrange, I_Eyz);
    axis image;
    title('E-intensity');
    xlabel('Y [\lambda_0]'); ylabel('Z [\lambda_0]');
    set(gcf, 'Name','Focal plane','NumberTitle','off');
    axis equal
    colorbar

    subplot(2, 2, 4);
    imagesc(yrange, zrange, I_Hyz);
    axis image;
    title('H-intensity');
    xlabel('Y [\lambda_0]'); ylabel('Z [\lambda_0]');
    set(gcf, 'Name','Focal plane','NumberTitle','off');
    axis equal
    colorbar
end 
%display('Minimal field')
%min(min(I_E))
%{
% --- Derivative helper function ---
function dfdx = derivative(f, x)
    h = 1e-6 * x;
    dfdx = (f(x + h) - f(x - h)) / (2*h);
end
%}


end 
