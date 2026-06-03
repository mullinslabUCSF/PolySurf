function [t,L,LM,LE,rpol,mocc] = polyWALKER_n(nW,iter,do,rdisc,rtip,kspring,Dt,co,phi)
% polyWALKER_n - function to calculate elongation rate of a central
% filament (WALKER) surrounded by nW other filaments competing for
% surface-bound monomers

% input parameters
% nW - vector containing numbers of WALKERS competing with central filament
% iter - number of iterations per condition
% do - surface density of polymerases
% rdisc - radius of the surface-interaction disc of each filament (nm)
% rtip - capture radius of the filament tip (nm)
% kspring - spring constant for filament restoring force (20K for 30nm)
% Dt - diffusion coefficient of the filament tip
% co - concentration of soluble profilin-actin (µM)
% phi - steric/electrostatic factor


% outputs
% t - final time of simulation
% L - array of output filament lengths
% LM - vector of mean values of data
% LE - vector of errors of elongation data
% rpol - array of radial polymerase positions
% mocc - array of polymerase occupancies

% set the time step 
dt = 5e-7;
% calculate monomer arrival rate to surface polymerases
km = 10*co;
% initialize the output arrays
L = zeros(iter,length(nW));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% pre-allocate for the rpol and mocc arrays
% N - number of polymerases (on average) to put in the central disc
N = ceil((do/1000000)*pi*(rdisc^2));
% expand the total number of polymerases/disc to cover a 2r x 2r square
N = ceil((4/3.1415)*N);
N
mtemp=zeros(4*N,iter); % average occupancy of each polymerase over entire run
rtemp=zeros(4*N,iter); % radial distance of each polymerase from center
mocc = zeros(iter*4*N,length(nW));
rpol = zeros(iter*4*N,length(nW));

% loop over the number of walkers
for i=1:length(nW)
    nW(i)
    for k=1:iter
        [t,L(k,i),rDUM,mDUM] = poly_polymerase_LITE(do,rdisc,rtip,kspring,Dt,km,nW(i),phi,dt);
        rtemp(:,k)=rDUM;
        mtemp(:,k)=mDUM;
    end
    mocc(:,i) = mtemp(:);
    rpol(:,i) = rtemp(:);
end

% correct the filament length to length at 1 second
tfact = 1/t;
L = tfact*L;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% plotting block
LM=zeros(1,length(nW));
for i=1:length(nW)
    LM(i)=mean(L(:,i));
    LE(i)=std(L(:,i));
end
figure(1)
% convert WALKER number to filament number density
FND = 340.*(1+nW);
errorbar(FND,LM,LE,"ok","markerfacecolor","black","MarkerSize",9)
% pretty up the graph and slap on some labels
box on
set(gca,'FontSize',18, 'FontName', 'Arial','LineWidth',2)
title('effect of filament competition','FontSize',22)
xlabel('barbed end density (/µm2)','FontSize',22)
ylabel('elongation rate (/sec)','FontSize',22)

return
end