function [rate_err,RATES,rSLP] = polysurf_cphiLITE(dens,rpol,k,D,co,iter,phi,dt)

% polysurf_conc - performs multiple constrained random walks on a 
% polymerase-studded membrane at various soluble profilin-actin
% concentrations; calculates the filament elongation rate; and plots the
% results. This version incorporates a steric-electrostatic factor (phi)
% and calls polymerasec2() (as opposed to polymerasec()

% modified again 03/03/2026 by RDM
% modified 07/01/2025 by RDM
% c. 2025 by RDM

% membrane surface 
% dens     % surface density of polymerases (/µm^2)
% rpol      % capture radius of polymerase 
% k        % effective elastic spring const for filament
% D        % effective diffusion coef for filament tip
% co       % vector of soluble actin concentrations
% iter     % number of times to run each polymerase reaction

% how many concentrations are we testing?
nr = length(co);
RATES = zeros(nr,iter);
rate_err = zeros(nr,2);

% hard code the size of the membrane interaction disc (nm)
rdisc = 30;

% N.B. - we assume that the kon for loading polymerases is the same as the
% diffusion-limited elongation rate of actin filaments in solution

for j=1:nr
    j
    for i=1:iter
        % calculate replenishment rate
        refill = 10*co(j);
        % call polymeraseb to generate length verus time data
        [t,L,dum1,dum2,dum3] = polymerasecLITE_ts(dens,rdisc,rpol,k,D,refill,phi,dt);
        % calculate the rate using final length and time
        RATES(j,i)=L/t;
    end
    rate_err(j,1)=mean(RATES(j,:));  %/pi;  % factor of pi
    rate_err(j,2)=std(RATES(j,:));   %/pi;  % factor of pi
end

% fit the log-log data
[rSLP] = onefit(log(co),log(rate_err(:,1)));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% generate the analytical solutions
% create a vector of concentrations
ca = [1:200]';
ca = ca./200;
ca = max(co).*ca;
[Ekondev,Esmoluc] = analytical(dens,rpol,30,33,D,ca,phi);

% add an empirical correction for the Gaussian shape of the tip envelope
% Ekondev = 1.25*Ekondev;
% Esmoluc = 1.25*Esmoluc;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure(1)
hold on
plot(co,RATES,'or',"MarkerSize",8,"MarkerFaceColor","red")
%plot(rad,rSLP(2)*(rad.^0.33),'Color','black','LineWidth',2)
plot(0,0)
hold off

figure(2)
hold on
% plot the simulation results

errorbar(co,rate_err(:,1),rate_err(:,2),'ok',"MarkerSize",9,"MarkerFaceColor","magenta",'LineWidth',2)
% plot the analytical solutions
plot(ca,Ekondev,'Color','black','LineStyle','--','LineWidth',2)
plot(ca,Esmoluc,'Color','black','LineWidth',2)

hold off

return
end

function [Ekondev,Esmoluc] = analytical(dens,rtip,rdisc,Dpa,Dt,co,phi)
% continuum_discrete compares results of Kondev's random walk solution with
% the continuum approach using the approximate solution to Fick's law. 

% N.B. this program compares the Kondev and Smoluchowski-based solutions to
% surface mediated filament assembly 

% RDM - 03/25/2026

% Rsmol - 2D Smoluchowski-style solution
% Rkond - 2D Kondev random walk

% dens - surface density in /µm^2
% rtip -radius of the filament tip and/or polymerase (in nm)
% rdisc - radius of the membrane interaction disc (in nm) 
% Dpa - diffusion coefficient of profilin-actin in µm^2/sec
% Dt - diffusion coefficient of filament tip in µm^2/sec
% co - vector of soluble actin concentrations (in µM)
% phi - fraction of collisions that are productive (steric factor)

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

% % what's the rate constant?
Rbpol = 4*pi*Dpa_nm*rtip*max(cnm)*(0.02)/max(co);

%%%%%%%%%%%%%%%%%%%%%%%%%% INITIAL CALCULATIONS %%%%%%%%%%%%%%%%%%%%%%%%%%%
% calculate rates for delivery to the small disc (polymerase) konco
Rbpol = 4*pi*Dpa_nm*rtip*cnm*(0.02);    % fix phi to polym. value
% calculate the Smoluchowski rate for solution filament elongation
Esoln = 4*pi*Dpa_nm*rtip*cnm*(0.02);    % keep phi fixed to meas. val.
% calculate deltas
delta1 = (rdisc^2/(4*Dt_nm))*Rbpol;
delta2 = (rtip^2/Dt_nm)*Rbpol;

% set up vectors to hold the two solutions
Ekondev=zeros(nc);
Esmoluc=zeros(nc);

% % Gaussian correction factor - accounts for spillover of diffusion tracks
gcf = 1.0;

% calculate the two rates
    for j=1:nc
        % get to calculatin'
        Ekondev(j) = gcf*4*dens_nm*Dt_nm*(pi*delta1(j)/(phi + pi*delta1(j)))*phi;
        Esmoluc(j) = gcf*4*dens_nm*Dt_nm*(pi*delta1(j)/(phi + pi*delta1(j)/(2.6*delta2(j)^0.125)))*phi;
    end

return
end