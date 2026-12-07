
%% ============================================================
% TRIANGULAR-LATTICE PHOTONIC CRYSTAL
% Plane Wave Expansion (PWE)
% TE and TM Band Structures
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

M = 8;
Nk = 25;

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
        else
            F = 2*pi*r*besselj(1,g*r)/(Acell*g);
        end

        if g < 1e-12

            epsG(i,j) = eps_bg + ...
                (eps_rod-eps_bg)*F;

            etaG(i,j) = 1/eps_bg + ...
                (1/eps_rod-1/eps_bg)*F;

        else

            epsG(i,j) = ...
                (eps_rod-eps_bg)*F;

            etaG(i,j) = ...
                (1/eps_rod-1/eps_bg)*F;

        end

    end

end

% Enforce Hermiticity

epsG = (epsG+epsG')/2;
etaG = (etaG+etaG')/2;

%% 5. HIGH-SYMMETRY PATH

Gamma = [0,0];

K = (2*b1+b2)/3;
Mpoint = (b1+b2)/2;

t = linspace(0,1,Nk+1)';

path1 = Gamma + t.*(Mpoint-Gamma);
path2 = Mpoint + t.*(K-Mpoint);
path3 = K + t.*(Gamma-K);

kpath = [path1(1:end-1,:); ...
         path2(1:end-1,:); ...
         path3];

NkTotal = size(kpath,1);

% Cumulative distance in reciprocal space

dk = diff(kpath,1,1);

kdist = [0; cumsum(sqrt(sum(dk.^2,2)))];

% High-symmetry point indices

sym_idx = [1, Nk+1, 2*Nk+1, NkTotal];

sym_labels = {'\Gamma','M','K','\Gamma'};

sym_pos = kdist(sym_idx);

%% 6. MATRIX PREPARATION

nBands = 20;

bands_TM = zeros(NkTotal,nBands);
bands_TE = zeros(NkTotal,nBands);

fprintf('\nCalculating band structures...\n');

%% 7. BAND STRUCTURE CALCULATION

for ik = 1:NkTotal

    kx = kpath(ik,1);
    ky = kpath(ik,2);

    Kx = kx+Gx;
    Ky = ky+Gy;

    K2 = Kx.^2+Ky.^2;

    %% TM POLARIZATION: Ez

    A_TM = diag(K2);

    ev_TM = eig(A_TM,epsG,'vector');
    ev_TM = real(ev_TM);

    tol_TM = 1e-10*max(1,max(abs(ev_TM)));

    % Remove only small negative numerical eigenvalues

    ev_TM(ev_TM<0 & ev_TM>-tol_TM) = 0;

    ev_TM = ev_TM(ev_TM>=0);
    ev_TM = sort(ev_TM);

    if numel(ev_TM)<nBands
        error('Insufficient TM eigenvalues at k-point %d.',ik);
    end

    bands_TM(ik,:) = ...
        sqrt(ev_TM(1:nBands))*a/(2*pi);

    %% TE POLARIZATION: Hz

    A_TE = complex(zeros(NG,NG));

    for i = 1:NG

        for j = 1:NG

            A_TE(i,j) = ...
                (Kx(i)*Kx(j)+Ky(i)*Ky(j))*etaG(i,j);

        end

    end

    A_TE = (A_TE+A_TE')/2;

    ev_TE = eig(A_TE);
    ev_TE = real(ev_TE);

    tol_TE = 1e-10*max(1,max(abs(ev_TE)));

    % Remove only small negative numerical eigenvalues

    ev_TE(ev_TE<0 & ev_TE>-tol_TE) = 0;

    ev_TE = ev_TE(ev_TE>=0);
    ev_TE = sort(ev_TE);

    if numel(ev_TE)<nBands
        error('Insufficient TE eigenvalues at k-point %d.',ik);
    end

    bands_TE(ik,:) = ...
        sqrt(ev_TE(1:nBands))*a/(2*pi);

end

%% 8. BAND GAP ANALYSIS

gaps_TM = find_gaps(bands_TM);
gaps_TE = find_gaps(bands_TE);

fprintf('\nTM band gaps:\n');
disp(gaps_TM);

fprintf('\nTE band gaps:\n');
disp(gaps_TE);

%% 9. PLOT TM BAND STRUCTURE

figure('Color','w');

plot(kdist,bands_TM,'LineWidth',1.2);

hold on;

for i = 2:length(sym_pos)-1
    xline(sym_pos(i),'k--','LineWidth',0.8);
end

hold off;

xticks(sym_pos);
xticklabels(sym_labels);

xlim([kdist(1),kdist(end)]);

xlabel('Wave vector');
ylabel('\omega a / 2\pi c');

title('TM Band Structure');

grid on;
box on;

set(gca,'FontSize',11,'LineWidth',1);

%% 10. PLOT TE BAND STRUCTURE

figure('Color','w');

plot(kdist,bands_TE,'LineWidth',1.2);

hold on;

for i = 2:length(sym_pos)-1
    xline(sym_pos(i),'k--','LineWidth',0.8);
end

hold off;

xticks(sym_pos);
xticklabels(sym_labels);

xlim([kdist(1),kdist(end)]);

xlabel('Wave vector');
ylabel('\omega a / 2\pi c');

title('TE Band Structure');

grid on;
box on;

set(gca,'FontSize',11,'LineWidth',1);

%% 11. EXPORT RESULTS

output_dir = fullfile(pwd,'Results');

if ~exist(output_dir,'dir')
    mkdir(output_dir);
end

writematrix(bands_TM,...
    fullfile(output_dir,'TM_Bands.csv'));

writematrix(bands_TE,...
    fullfile(output_dir,'TE_Bands.csv'));

writematrix(gaps_TM,...
    fullfile(output_dir,'TM_Gaps.csv'));

writematrix(gaps_TE,...
    fullfile(output_dir,'TE_Gaps.csv'));

writematrix([kdist,bands_TM],...
    fullfile(output_dir,'TM_Bands_With_kdist.csv'));

writematrix([kdist,bands_TE],...
    fullfile(output_dir,'TE_Bands_With_kdist.csv'));

exportgraphics(figure(1),...
    fullfile(output_dir,'TM_Band_Structure.png'),...
    'Resolution',300);

exportgraphics(figure(2),...
    fullfile(output_dir,'TE_Band_Structure.png'),...
    'Resolution',300);

fprintf('\nBand structure calculation completed.\n');
fprintf('Results saved in: %s\n',output_dir);

%% ============================================================
% LOCAL FUNCTION: BAND GAP ANALYSIS
%% ============================================================

function gaps = find_gaps(bands)

    nBands = size(bands,2);

    gaps = [];

    for ib = 1:nBands-1

        lower = max(bands(:,ib));
        upper = min(bands(:,ib+1));

        if upper > lower

            gaps = [gaps; ...
                ib,lower,upper,upper-lower];

        end

    end

end
