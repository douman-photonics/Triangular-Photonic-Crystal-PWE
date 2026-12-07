
%% ============================================================
% TRIANGULAR-LATTICE PHOTONIC CRYSTAL
% Full Brillouin-Zone Band-Gap Investigation
% Plane Wave Expansion (PWE)
%
% TM: Gap between bands 1 and 2
% TE: Gap between bands 4 and 5
%
% Author: Douman
% MATLAB R2024a
%% ============================================================

clear;
clc;
close all;

%% 1. PHYSICAL PARAMETERS

a = 1.0;
r = 0.20*a;

n_rod = 3.4;
n_bg  = 1.0;

eps_rod = n_rod^2;
eps_bg  = n_bg^2;

M = 14;

% Number of points along each Cartesian grid direction
Ngrid = 71;

% Number of lowest bands to calculate
nBands = 6;

%% 2. REAL AND RECIPROCAL LATTICE

a1 = a*[1,0];
a2 = a*[0.5,sqrt(3)/2];

Acell = abs(det([a1(:),a2(:)]));

b1 = 2*pi/a*[1,-1/sqrt(3)];
b2 = 2*pi/a*[0,2/sqrt(3)];

%% 3. PLANE-WAVE BASIS

m = -M:M;
n = -M:M;

[MM,NN] = meshgrid(m,n);

MM = MM(:);
NN = NN(:);

G = MM.*b1 + NN.*b2;

Gx = G(:,1);
Gy = G(:,2);

NG = length(Gx);

fprintf('Number of plane waves: %d\n',NG);

%% 4. FOURIER COEFFICIENTS

epsG = complex(zeros(NG,NG));
etaG = complex(zeros(NG,NG));

for i = 1:NG

    for j = 1:NG

        dG = G(i,:)-G(j,:);
        g = norm(dG);

        if g < 1e-12
            F = pi*r^2/Acell;
            deltaG = 1;
        else
            F = 2*pi*r*besselj(1,g*r)/(Acell*g);
            deltaG = 0;
        end

        epsG(i,j) = ...
            eps_bg*deltaG + (eps_rod-eps_bg)*F;

        etaG(i,j) = ...
            (1/eps_bg)*deltaG + ...
            (1/eps_rod-1/eps_bg)*F;

    end

end

% Enforce Hermiticity

epsG = (epsG+epsG')/2;
etaG = (etaG+etaG')/2;

% Check positive definiteness of the dielectric matrix

[~,p_eps] = chol(epsG);

if p_eps ~= 0
    error('The dielectric matrix epsG is not positive definite.');
end

%% 5. CONSTRUCT THE FIRST BRILLOUIN ZONE

% Vertices of the hexagonal first Brillouin zone

K1 = (2*b1+b2)/3;
K2 = (b1+2*b2)/3;
K3 = (-b1+b2)/3;

BZ_vertices = [
     K1
     K2
     K3
    -K1
    -K2
    -K3
];

% Cartesian sampling grid

kx_min = min(BZ_vertices(:,1));
kx_max = max(BZ_vertices(:,1));

ky_min = min(BZ_vertices(:,2));
ky_max = max(BZ_vertices(:,2));

kx_values = linspace(kx_min,kx_max,Ngrid);
ky_values = linspace(ky_min,ky_max,Ngrid);

[KX,KY] = meshgrid(kx_values,ky_values);

% Keep only points inside the hexagonal Brillouin zone

inside = inpolygon( ...
    KX(:),KY(:), ...
    BZ_vertices(:,1),BZ_vertices(:,2));

kBZ = [KX(inside),KY(inside)];

NkBZ = size(kBZ,1);

fprintf('\nBrillouin-zone sampling:\n');
fprintf('Grid size: %d x %d\n',Ngrid,Ngrid);
fprintf('Number of sampled k-points: %d\n',NkBZ);

%% 6. PREPARE BAND ARRAYS

bands_TM = zeros(NkBZ,nBands);
bands_TE = zeros(NkBZ,nBands);

% Iterative eigensolver options

opts.tol = 1e-10;
opts.maxit = 2000;
opts.p = max(20,2*nBands+8);
opts.isreal = false;

fprintf('\nUsing iterative eigensolver (eigs).\n');
fprintf('Number of requested bands: %d\n',nBands);

fprintf('\nCalculating bands over the full Brillouin zone...\n');

%% 7. FULL BRILLOUIN-ZONE CALCULATION

for ik = 1:NkBZ

    kx = kBZ(ik,1);
    ky = kBZ(ik,2);

    Kx = kx+Gx;
    Ky = ky+Gy;

    K2 = Kx.^2+Ky.^2;

    %% TM POLARIZATION: Ez

    A_TM = diag(K2);

    [~,D_TM,flag_TM] = eigs( ...
        A_TM,epsG,nBands,'smallestreal',opts);

    if flag_TM ~= 0
        error('TM eigensolver did not converge at k-point %d.',ik);
    end

    ev_TM = real(diag(D_TM));
    ev_TM = sort(ev_TM,'ascend');

    tol_TM = 1e-10*max(1,max(abs(ev_TM)));

    ev_TM(ev_TM<0 & ev_TM>-tol_TM) = 0;

    if any(ev_TM < -tol_TM)
        error('Significant negative TM eigenvalue at k-point %d.',ik);
    end

    bands_TM(ik,:) = ...
        sqrt(ev_TM(1:nBands))*a/(2*pi);


    %% TE POLARIZATION: Hz

    % Vectorized construction of the TE matrix
Kx = kx + Gx(:);
Ky = ky + Gy(:);
    K_matrix = Kx*Kx.' + Ky*Ky.';

    A_TE = K_matrix.*etaG;

    A_TE = (A_TE+A_TE')/2;

    [~,D_TE,flag_TE] = eigs( ...
        A_TE,nBands,'smallestreal',opts);

    if flag_TE ~= 0
        error('TE eigensolver did not converge at k-point %d.',ik);
    end

    ev_TE = real(diag(D_TE));
    ev_TE = sort(ev_TE,'ascend');

    tol_TE = 1e-10*max(1,max(abs(ev_TE)));

    ev_TE(ev_TE<0 & ev_TE>-tol_TE) = 0;

    if any(ev_TE < -tol_TE)
        error('Significant negative TE eigenvalue at k-point %d.',ik);
    end

    bands_TE(ik,:) = ...
        sqrt(ev_TE(1:nBands))*a/(2*pi);


    %% PROGRESS REPORT

    if mod(ik,50)==0 || ik==NkBZ

        fprintf('Completed %d / %d k-points\n',ik,NkBZ);

    end

    % Release temporary matrices

    clear A_TM A_TE K_matrix D_TM D_TE

end

fprintf('\nBand calculation completed.\n');

%% 8. TM GAP: BETWEEN BANDS 1 AND 2

TM_lower = max(bands_TM(:,1));
TM_upper = min(bands_TM(:,2));

[~,idx_TM_lower] = max(bands_TM(:,1));
[~,idx_TM_upper] = min(bands_TM(:,2));

TM_gap_width = TM_upper-TM_lower;

TM_gap_center = (TM_upper+TM_lower)/2;

TM_relative_gap = ...
    TM_gap_width/TM_gap_center;

fprintf('\n========================================\n');
fprintf('TM GAP: BETWEEN BANDS 1 AND 2\n');
fprintf('========================================\n');

fprintf('Maximum of band 1: %.8f\n',TM_lower);
fprintf('Minimum of band 2: %.8f\n',TM_upper);
fprintf('Gap width:         %.8f\n',TM_gap_width);
fprintf('Relative gap:      %.4f %%\n', ...
    100*TM_relative_gap);

fprintf('\nLocation of upper edge of band 1:\n');
fprintf('kx = %.6f, ky = %.6f\n', ...
    kBZ(idx_TM_lower,1),kBZ(idx_TM_lower,2));

fprintf('\nLocation of lower edge of band 2:\n');
fprintf('kx = %.6f, ky = %.6f\n', ...
    kBZ(idx_TM_upper,1),kBZ(idx_TM_upper,2));

if TM_gap_width>0

    fprintf('\nA TM gap is found on the sampled grid.\n');

else

    fprintf('\nNo TM gap is found on the sampled grid.\n');

end

%% 9. TE GAP: BETWEEN BANDS 4 AND 5

TE_lower = max(bands_TE(:,4));
TE_upper = min(bands_TE(:,5));

[~,idx_TE_lower] = max(bands_TE(:,4));
[~,idx_TE_upper] = min(bands_TE(:,5));

TE_gap_width = TE_upper-TE_lower;

TE_gap_center = (TE_upper+TE_lower)/2;

TE_relative_gap = ...
    TE_gap_width/TE_gap_center;

fprintf('\n========================================\n');
fprintf('TE GAP: BETWEEN BANDS 4 AND 5\n');
fprintf('========================================\n');

fprintf('Maximum of band 4: %.8f\n',TE_lower);
fprintf('Minimum of band 5: %.8f\n',TE_upper);
fprintf('Gap width:         %.8f\n',TE_gap_width);
fprintf('Relative gap:      %.4f %%\n', ...
    100*TE_relative_gap);

fprintf('\nLocation of upper edge of band 4:\n');
fprintf('kx = %.6f, ky = %.6f\n', ...
    kBZ(idx_TE_lower,1),kBZ(idx_TE_lower,2));

fprintf('\nLocation of lower edge of band 5:\n');
fprintf('kx = %.6f, ky = %.6f\n', ...
    kBZ(idx_TE_upper,1),kBZ(idx_TE_upper,2));

if TE_gap_width>0

    fprintf('\nA TE gap is found on the sampled grid.\n');

else

    fprintf('\nNo TE gap is found on the sampled grid.\n');

end

%% 10. SAVE GAP ANALYSIS

output_dir = fullfile(pwd,'Results');

if ~exist(output_dir,'dir')
    mkdir(output_dir);
end

Polarization = {'TM';'TE'};

LowerBand = [1;4];
UpperBand = [2;5];

LowerEdge = [TM_lower;TE_lower];
UpperEdge = [TM_upper;TE_upper];

GapWidth = [TM_gap_width;TE_gap_width];

RelativeGapPercent = ...
    100*[TM_relative_gap;TE_relative_gap];

GapResults = table( ...
    Polarization,LowerBand,UpperBand, ...
    LowerEdge,UpperEdge,GapWidth, ...
    RelativeGapPercent);

writetable(GapResults, ...
    fullfile(output_dir,'Full_BZ_Gap_Analysis.csv'));

writematrix(kBZ, ...
    fullfile(output_dir,'BZ_k_points.csv'));

writematrix(bands_TM, ...
    fullfile(output_dir,'Full_BZ_TM_Bands.csv'));

writematrix(bands_TE, ...
    fullfile(output_dir,'Full_BZ_TE_Bands.csv'));

%% 11. SAVE BAND-EDGE LOCATIONS

EdgeName = {
    'TM maximum band 1'
    'TM minimum band 2'
    'TE maximum band 4'
    'TE minimum band 5'
    };

EdgeKx = [
    kBZ(idx_TM_lower,1)
    kBZ(idx_TM_upper,1)
    kBZ(idx_TE_lower,1)
    kBZ(idx_TE_upper,1)
    ];

EdgeKy = [
    kBZ(idx_TM_lower,2)
    kBZ(idx_TM_upper,2)
    kBZ(idx_TE_lower,2)
    kBZ(idx_TE_upper,2)
    ];

EdgeFrequency = [
    TM_lower
    TM_upper
    TE_lower
    TE_upper
    ];

EdgeTable = table( ...
    EdgeName,EdgeKx,EdgeKy,EdgeFrequency);

writetable(EdgeTable, ...
    fullfile(output_dir,'Band_Edge_Locations.csv'));

%% 12. PLOT BRILLOUIN-ZONE SAMPLING

figure('Color','w');

fill(BZ_vertices(:,1),BZ_vertices(:,2), ...
    [0.92 0.95 1.00], ...
    'EdgeColor','k', ...
    'LineWidth',1.5);

hold on;

scatter(kBZ(:,1),kBZ(:,2),12,'filled');

axis equal;

xlabel('k_x');
ylabel('k_y');

title('Full Brillouin-Zone Sampling');

grid on;
box on;

hold off;

exportgraphics(gcf, ...
    fullfile(output_dir,'Brillouin_Zone_Sampling.png'), ...
    'Resolution',300);

%% 13. PLOT SELECTED BAND EDGES OVER THE BZ

figure('Color','w');

scatter(kBZ(:,1),kBZ(:,2),35,bands_TM(:,1),'filled');

axis equal;
colorbar;

xlabel('k_x');
ylabel('k_y');

title('TM Band 1: Frequency Distribution');

grid on;
box on;

exportgraphics(gcf, ...
    fullfile(output_dir,'TM_Band1_BZ.png'), ...
    'Resolution',300);

figure('Color','w');

scatter(kBZ(:,1),kBZ(:,2),35,bands_TM(:,2),'filled');

axis equal;
colorbar;

xlabel('k_x');
ylabel('k_y');

title('TM Band 2: Frequency Distribution');

grid on;
box on;

exportgraphics(gcf, ...
    fullfile(output_dir,'TM_Band2_BZ.png'), ...
    'Resolution',300);

figure('Color','w');

scatter(kBZ(:,1),kBZ(:,2),35,bands_TE(:,4),'filled');

axis equal;
colorbar;

xlabel('k_x');
ylabel('k_y');

title('TE Band 4: Frequency Distribution');

grid on;
box on;

exportgraphics(gcf, ...
    fullfile(output_dir,'TE_Band4_BZ.png'), ...
    'Resolution',300);

figure('Color','w');

scatter(kBZ(:,1),kBZ(:,2),35,bands_TE(:,5),'filled');

axis equal;
colorbar;

xlabel('k_x');
ylabel('k_y');

title('TE Band 5: Frequency Distribution');

grid on;
box on;

exportgraphics(gcf, ...
    fullfile(output_dir,'TE_Band5_BZ.png'), ...
    'Resolution',300);

%% 14. COMPLETION

fprintf('\n========================================\n');
fprintf('FULL BRILLOUIN-ZONE ANALYSIS COMPLETED\n');
fprintf('========================================\n');

fprintf('Results saved in:\n%s\n',output_dir);
