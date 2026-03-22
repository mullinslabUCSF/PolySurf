function [rate_err,RATES] = polysurf_DC(dens,rad,ks,D,co,iter)
% this version of polysurf varies both the solution concentration and the
% surface polymerase concentration. 

% dens   surface density of polymerases (in # of polymerases per disc)
% rad    radius around polymerase where filament tip grabs monomer (2 nm)
% ks     effective elastic spring const for filament (4200 for rdisc=44 nm)
% D      effective diffusion coef for filament tip in µm^2/sec (4)
% co     vector of soluble actin concentrations (in µM)
% iter   number of times to run each polymerase reaction (typically 10)

% how many concentrations are we testing?
nc = length(co);
% how many densities are we testing
nd = length(dens);

RATES = zeros(nc,iter,nd);
rate_err = zeros(nc,nd,2);

% convert co to rate of arrival to the surface absorbers (Berg and Purcell)
% N.B. - for the most meaningful set of parameters the rate constant for
% monomer arrival to the surface-bound polymerases is given by 
% kon = 4 Dpa rpol 
% given Dpa = 4 µm^2/s and rpol = 2 nm, kon = 19.2/µM*s
% convert co to rate of arrival
konco=19.2*co;
%konco=10*co;

% fitting factor
ff=0.5;
konco=ff*konco;

% rmsi is a vector of rms tip displacements from calls to polymerasec
% rms_AVG is the average RMS deviation over the entire run
rms_AVG = 0;
% totCALL is the total number of times that the function calls polymerasec
totCALL=iter*nc*nd;

% iterate over densities
for q=1:nd
    q
    % iterate over concentrations
    for j=1:nc
        % iterate over... er... um... iterations?
        for i=1:iter
            % call polymerasec to generate length verus time data
            [t,L,dum1,dum2,rmsi] = polymerasec(dens(q),rad,ks,D,konco(j));

            % calculate the rate by fitting length versus time
            % linear least-squares fitting
            Y=L';                  % this holds the measured Y values
            A=ones(length(L),2);   % A is the design matrix
            A(:,2)=t;
            % solve the linear least squares problem:
            M=A'*A;
            B=M\(A'*Y);
            RATES(j,i,q)=B(2);

            % update the sum of rms deviations
            rms_AVG = rms_AVG + rmsi;
        end

        % store the rate and error in the output matrix
        rate_err(j,q,1)=mean(RATES(j,:,q));
        rate_err(j,q,2)=std(RATES(j,:,q));
    end
end

% calculate the average rms deviation from the sum
rms_AVG = rms_AVG/totCALL

figure(2)
hold on
for q=1:nd
    qcol=[0.33*rand+(q-1)*0.33 (q-1)*0.33 (q-1)*0.33];
    errorbar(co,rate_err(:,q,1),rate_err(:,q,2),'ok',...
        "MarkerSize",11,"MarkerFaceColor",qcol,'LineWidth',2)
end
% pretty up the graph
set(gca,'FontSize',14, 'FontName', 'Arial')
% throw on some labels
title('encounter rate versus concentration','FontSize',20)
xlabel('concentration (µM)','FontSize',18)
ylabel('rate (/sec)','FontSize',18)
hold off

return
end