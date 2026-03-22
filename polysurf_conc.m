function [rate_err,RATES,rSLP] = polysurf_conc(dens,rad,k,D,co,iter)

% polysurf_conc - performs multiple constrained random walks on a 
% polymerase-studded membrane at various soluble profilin-actin
% concentrations; calculates the filament elongation rate; and plots the
% results

% modified 07/01/2025 by RDM
% c. 2025 by RDM

% membrane surface 
% dens;    % surface density of polymerases
% rad=2.0; % radius around polymerase where filament tip grabs monomer
% k=2.0;   % effective elastic spring const for filament
% D=4;     % effective diffusion coef for filament tip
% co;      % vector of soluble actin concentrations
% iter;    % number of times to run each polymerase reaction

% how many concentrations are we testing?
nr = length(co);
RATES = zeros(nr,iter);
rate_err = zeros(nr,2);

% N.B. - for the most meaningful set of parameters the rate constant for
% monomer arrival to the surface-bound polymerases is given by 
% kon = 4 Dpa rpol 
% given Dpa = 4 µm^2/s and rpol = 2 nm, kon = 19.2/µM*s
% convert co to rate of arrival
co=19.2*co;

for j=1:nr
    for i=1:iter
        % call polymeraseb to generate length verus time data
        [t,L,dum1,dum2,dum3] = polymerasec(dens,rad,k,D,co(j));

        % calculate the rate by fitting length versus time
        % build the design matrix
        Y=L';                  % this holds the measured Y values
        A=ones(length(L),2);     % A is the design matrix
        A(:,2)=t;
        % solve the linear least squares problem:
        M=A'*A;
        B=M\(A'*Y);
        RATES(j,i)=B(2);
    end
    rate_err(j,1)=mean(RATES(j,:));
    rate_err(j,2)=std(RATES(j,:));
end

% fit the log-log data
[rSLP] = onefit(log(co),log(rate_err(:,1)));

figure(1)
hold on
plot(3.1415*co/10,RATES,'ob',"MarkerSize",8,"MarkerFaceColor","blue")
%plot(rad,rSLP(2)*(rad.^0.33),'Color','black','LineWidth',2)
plot(0,0)
hold off

figure(2)
hold on
errorbar(3.1415*co/10,rate_err(:,1),rate_err(:,2),'ob',"MarkerSize",9,"MarkerFaceColor","blue",'LineWidth',2)
hold off

return
end