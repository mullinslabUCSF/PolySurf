function [t,L,rpol,mocc] = poly_polymerase_LITE(do,rdisc,rt,k,Df,km,nW,phi,dt)
% this version of poly_polymerase() has physically meaningful parameter 
% values and follows the elongation of a central filament (WALKER) in
% the presence of additional (nW), symmetricallly distributed WALKERS
% whose equilibrium positions are offset (by Wd) from the origin.
% 
% this function does not plot the results, so it is suitable for multiple
% calls from another program

% N - number of polymerases (on average) to put in the central disc
%       (THIS IS A PROXY FOR DENSITY)
% rt - radius of interaction around polymerase (nm)
% k - effective elastic spring constant for filament
% Df - diffusion coef for filament tip (µm^2/sec)
% km - rate of monomer arrival to polymerase (sec-1)
% nW - number of additional walkers
% phi - steric/electrostatic factor for monomer transfer
% dt - time step (caution: must be small or it will limit elongation rate)

% t - final time point
% L - final filament length
% mvt - time-dependent average occupancy of polymerases
% mocc - time-averaged occupancy of each polymerase
% rpol - radial distance of all polymerases from origin

% Conversions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Df from µm^2/sec to nm^2/sec
Df = 1000000*Df; 
% do from /µm^2 to /nm^2
do = do/1000000;
% N - number of polymerases (on average) to put in the central disc
N = ceil(do*pi*(rdisc^2));
% expand the total number of polymerases/disc to cover a 2r x 2r square
N = ceil((4/3.1415)*N);

% set up some time parameters (CAUTION: dt can limit elongation rate)
tend=0.2;
% count the total number of time steps
nt=ceil(tend/dt); 
% set t=0 for some quality control counting later
t=0;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% For this version we will have multiple random walkers
% make a vector for holding walker numbers
VW=[1:nW+1]';
% pre-allocate space for the equilibrium position for ALL the WALKERS
xWeq=zeros(nW+1,1);
yWeq=zeros(nW+1,1);
% set the equilibrium position of the central WALKER (#1) to (0,0) 
xWeq(1)=0; yWeq(1)=0;
% create a hexagonal lattice to hold the other walkers
% Wd - distance from additional walker equilibrium points to origin.
if nW == 0 
    % do nothing
elseif nW <= 3
    Wd = rdisc/2;
    theta=2*pi/nW;
    for i=2:nW+1
        xWeq(i)=Wd*cos(theta*(i-1));
        yWeq(i)=Wd*sin(theta*(i-1));
    end
elseif nW <= 9
    % first layer
    Wd = rdisc/3;
    theta=2*pi/3;
    for i=2:4
        xWeq(i)=Wd*cos(theta*(i-1));
        yWeq(i)=Wd*sin(theta*(i-1));
    end
    % second layer
    Wd = 2*rdisc/3;
    theta=2*pi/(nW-3);
    for i=5:nW+1
        xWeq(i)=Wd*cos((2*pi/(2*(nW-3)))+theta*(i-5));
        yWeq(i)=Wd*sin((2*pi/(2*(nW-3)))+theta*(i-5));
    end
end
% DON'T ADD MORE THAN 9 WALKERS

% %%%%%%%%% test
% figure(1)
% plot(xWeq,yWeq,"ok","markerfacecolor","black")
% hold on
% rectangle('Position',[-rdisc -rdisc 2*rdisc 2*rdisc],'Curvature',[1 1],'EdgeColor','c','LineStyle','--','LineWidth',3);
% box on
% axis equal
% %%%%%%%%% end test

% keep track of collisions and transfers
phitC = zeros(nW+1,1);      % running hit counter
pcollC = zeros(nW+1,1);     % running collision counter
pcoll0 = zeros(nW+1,1);     % collision condition (1 = in contact)
pcoll1 = zeros(nW+1,1);     % old collision (1 = previously in contact)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% distribute polymerases so they are random, uniform and non-overlapping
%
% N.B. the 'central disc' is a normalized circle with radius 0.5 that
% corresponds to the disc defined by the RMS displacement of an actin
% filament tip adjacent to the membrane. We distribute the polymerases into
% a square that is twice the diameter of this circle and then expand it to
% the correct dimensions, defined by the expansion factor (efact)

% expansion factor - i.e. radius of central disc in nm
% (WARNING - the is hard-coded so you need to use k=20000
efact=rdisc;
% call pdistrib and pad the interaction radii with an extra 3 nm 
[x,y] = pdistrib(N,(rt+3)/(2*efact));

% expand the polymerase zone to cover physiological search disc
x=2*efact*x;
y=2*efact*y;
% calculate the radial distance of each polymerase from origin
rpol=sqrt(x.*x+y.*y);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% %%%%%%%%%%%% count polymerases within the circle %%%%%%%%%%%%%%%%%%%%%%%%%%
% pcount = 0;
% for jj=1:4*N
%     if rpol(jj) < rdisc
%         pcount = pcount+1;
%     end
% end
% pcount
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% initialize some vectors
m=ones(4*N,1);     % initial state of polymerases is loaded
mocc=zeros(4*N,1); % average occupancy of each polymerase over entire run
mvt=zeros(nt,1);   % follow the total occupancy of polymerases over time
L=0;               % initial filament length

% calculate the 1-dimensional distance step, delta. IMPORTANT
delta = sqrt(2*Df*dt);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% pre-equilibrate the polymerases for some fraction of the simulation time
% set the pre-equil tip positions to their respective zeros
xp0=zeros(nW+1,1); 
xp1=zeros(nW+1,1); 
yp0=zeros(nW+1,1); 
yp1=zeros(nW+1,1);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%for j=1:floor(nt/5)
for j=1:nt
    % WALKERS walk
    for i=1:nW+1
        xp1(i)=xp0(i)-dt*k*(xp0(i)-xWeq(i))+delta*randn; % tip random walk
        yp1(i)=yp0(i)-dt*k*(yp0(i)-yWeq(i))+delta*randn; % tip random walk
    end

    for jj=1:4*N
        ra=rand; 
        if m(jj)==0 && km*dt>ra 
            m(jj)=1; % monomer arrives
        elseif m(jj)==0 && km*dt<ra 
            m(jj)=0; % or doesn't arrive
        elseif m(jj)==1
            % check to see whether any WALKER grabs a monomer
            % run through the WALKERS in the new random order
            for kk=1:nW+1
                if m(jj)==1 && ((xp1(kk)-x(jj))^2+(yp1(kk)-y(jj))^2)<rt^2 
                    % WALKER VW(kk) hit a polymerase! Detect collision!
                    pcoll0(kk) = 1;
                    ra = rand;
                    % you get one bite at the apple
                    if ra < phi && pcoll1(kk) == 0  
                        % polymerase loses a monomer
                        m(jj)=0;
                    else
                        m(jj)=1;
                        % denied!
                    end            
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                end
            end
        end
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % reset/update the collision conditions
    pcoll1=pcoll0;
    pcoll0=zeros(nW+1,1);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % update the *p0 vectors
    xp0=xp1;
    yp0=yp1;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

for j=1:nt-1    
    % WALKERS walk!
    for i=1:nW+1
        xp1(i)=xp0(i)-dt*k*(xp0(i)-xWeq(i))+delta*randn; % tip random walk
        yp1(i)=yp0(i)-dt*k*(yp0(i)-yWeq(i))+delta*randn; % tip random walk
    end

    % increment time (largely for quality control)
    t = t+dt;

    % shuffle the order of checking the filaments
    VW = VW(randperm(length(VW)));
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % run through the polymerases first (might as well)
    for jj=1:4*N
        ra=rand; 
        if m(jj)==0 && km*dt>ra 
            m(jj)=1; % monomer arrives
        elseif m(jj)==0 && km*dt<ra 
            m(jj)=0; % or doesn't arrive
        elseif m(jj)==1
            % check to see whether any WALKER grabs a monomer
            for kk=1:nW+1
                if m(jj)==1 && ((xp1(VW(kk))-x(jj))^2+(yp1(VW(kk))-y(jj))^2)<rt^2 
                    % WALKER VW(kk) hit a polymerase! Detect collision!
                    pcoll0(VW(kk)) = 1;
                    ra = rand;
                    % you get one bite at the apple
                    if ra < phi && pcoll1(VW(kk)) == 0  
                        % polymerase loses a monomer
                        m(jj)=0;
                        % is this the central WALKER?
                        if VW(kk)==1
                            L=L+1;
                        end
                    else
                        m(jj)=1;
                        % denied!
                    end            
                end
            end
        end
        % add to the average of the current polymerase
        mocc(jj)=mocc(jj)+m(jj);
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % record the occupancy of the polymerases
    mvt(j) = sum(m)/length(m);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % reset the collision conditions
    pcoll1=pcoll0;
    pcoll0=zeros(nW+1,1);
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % finally, update the xp0 and yp0 vectors
    xp0=xp1;
    yp0=yp1;
end

% normalize the occupancies
mocc=mocc./nt;

return 
end

function [xo,yo] = pdistrib(Ntarg,Rpack)
% distribute targets in a square twice the width of the central disc
% Ntarg - is the number of targets to distribute in a 2x2 square
% Rpack - is the minimum packing distance between target centers

% initialize outputs
xo = zeros(4*Ntarg,1);
yo = zeros(4*Ntarg,1);

for i=1:4*Ntarg
    % preset tdist to zero
    overlap=1;
    while overlap==1
        % pick random positions for x and y between -1 and +1
        xo(i) = 2*rand()-1;
        yo(i) = 2*rand()-1;
        % make sure that the targets don't overlap
        overlap = 0;
        if i>1
            for j=1:i-1
                tdist = (xo(i)-xo(j))^2+(yo(i)-yo(j))^2;
                if sqrt(tdist)<2*Rpack
                    overlap = 1;
                end
            end
        end
    end
end

return
end