function [Ekondev,Esmoluc] = continuum_discrete(dens,rtip,rdisc,Dpa,Dt,co,phi)
% continuum_discrete compares results of Kondev's random walk solution with
% the continuum approach using Smoluchowski's limit in two dimensions 

% N.B. this program compares the Kondev and Smoluchowski-based solutions to
% surface mediated filament assembly 

% RDM - 03/25/2026
% RDM - 05/17/2026 REVISED to replace approx. Fick's Law with Smoluchowski

% Rsmol - 2D Smoluchowski-style solution
% Rkond - 2D Kondev random walk

% dens - vector of surface densities in /µm^2
% rtip -radius of the filament tip and/or polymerase (in nm)
% rdisc - radius of the membrane interaction disc (in nm) 
% Dpa - diffusion coefficient of profilin-actin in µm^2/sec
% Dt - diffusion coefficient of filament tip in µm^2/sec
% co - vector of soluble actin concentrations (in µM)
% phi - fraction of collisions that are productive (steric factor)

% number of surface densities to test
nd = length(dens);
% number of solution concentrations for analytical formula
nc = length(co);

%%%%%%%%%%%%%%%%%%%%%%%%%% CONVERSIONS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% convert the concentration to molecules per cubic nanometer
cnm = co*(6.02)*(10^-7);
% convert diffusion coefficients to nm^2/sec
Dt_nm = Dt*(10^6);
Dpa_nm = Dpa*(10^6);
% convert density to molecules/nm^2
dens_nm=dens/1000000;

%%%%%%%%%%%%%%%%%%%%%%%%%% INITIAL CALCULATIONS %%%%%%%%%%%%%%%%%%%%%%%%%%%
% calculate Berg rates for delivery to the small disc (polymerase) konco
%Rbpol = 4*Dpa_nm*rtip*cnm*phi;
% or just forget about Berg and add back the pi
Rbpol = 4*pi*Dpa_nm*rtip*cnm*phi;
% calculate the Smoluchowski rate for solution filament elongation
Esoln = 4*pi*Dpa_nm*rtip*cnm*phi;
% calculate deltas
delta1 = (rdisc^2/(4*Dt_nm))*Rbpol;
delta2 = (rtip^2/Dt_nm)*Rbpol;


% calculate the number of particles in the membrane interaction disc
numpart = floor(dens_nm*(pi*rdisc^2));

% set up matrices to hold the two solutions
Ekondev=zeros(nc,nd);
Esmoluc=zeros(nc,nd);

% calculate the two rates for all the various densities
for i=1:nd
    for j=1:nc
        % get to calculatin'
        Ekondev(j,i) = 4*dens_nm(i)*Dt_nm*(pi*delta1(j)/(phi + pi*delta1(j)))*phi;
        %Esmoluc(j,i) = 4*dens_nm(i)*Dt_nm*(pi*delta1(j)/(phi + pi*delta1(j)/(2.6*delta2(j)^0.125)))*phi;
        beta = pi/(log(1/(dens_nm(i) * (rtip^2))));
        Esmoluc(j,i) = 4*dens_nm(i)*Dt_nm*(pi*delta1(j)/(beta*phi + pi*delta1(j)))*beta*phi;
    end
end

% now plot the whole mess
figure(1)
hold on
qcol=[0.8 0.8 0.2; 0.9 0.5 0.9; 0.5 0.5 0.9];
for q=1:nd
    % first, Kondev solutions
    plot(co,Ekondev(:,q),'Color','black','LineWidth',2)
    % then the continuous, Smoluchowski solutions
    plot(co,Esmoluc(:,q),'Color','black','LineStyle','--','LineWidth',2)
    %plot(co,Esmoluc(:,q),'Color',qcol(q,:),'LineWidth',2)
    
end
% 
% % finally, plot the rate of solution-mediated elongation of a filament
% plot(co,Esoln,'Color','black','LineWidth',2)
box on

% pretty up the graph
set(gca,'FontSize',18, 'FontName', 'Arial','LineWidth',2)

% throw on some labels
title('elongation rate versus concentration','FontSize',20)
xlabel('concentration (µM)','FontSize',24)
ylabel('rate (/sec)','FontSize',24)
hold off

return
end