function [t,L,rpol,mocc,rms,phitC] = polymerasec2b(do,rdisc,rt,k,Df,km,phi)
% this version of polymerase() has physically meaningful parameter values
% and incorporates a steric-electrostatic factor (phi). 

% do - surface density of polymerases (/µm^2)
% rdisc - radius of the membrane interaction disc (nm)
% rt - capture radius of the polymerase/filament tip (nm)
% k - effective elastic spring constant for filament
% Df - diffusion coef for filament tip (µm^2/sec)
% km - rate of monomer arrival to polymerase (sec-1)
% phi - fraction of collisions that result in binding

% t - final time point (scalar)
% L - final filament length (scalar)
% rpol - radial distance of all polymerases from origin
% mocc - time-averaged occupancy of each polymerase
% rms - rms displacement from center 
% phitC - polymerase hit rate

% Conversions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Df from µm^2/sec to nm^2/sec
Df = 1000000*Df; 
% do from /µm^2 to /nm^2
do = do/1000000;
% N - number of polymerases (on average) to put in the central disc
N = ceil(do*pi*(rdisc^2));
% expand the total number of polymerases/disc to cover a 2r x 2r square
N = ceil((4/3.1415)*N);

% set up the time vector (CAUTION: dt limits maximum polymerization rate)
tend=0.1;
dt=0.0000005;   % 0.5 µs 
t=(0:dt:tend);
nt=length(t); 
% now set up to plot a fraction of the total random walk length
plength=floor(nt/5);

% set tip position vectors to zero
xt=zeros(nt,1);
yt=zeros(nt,1); 
% set the tip radial distance vector to zero
rxy=zeros(nt,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% distribute polymerases so they are random, uniform and non-overlapping
%
% N.B. the 'central disc' is a normalized circle with radius 0.5 that
% corresponds to the disc defined by the RMS displacement of an actin
% filament tip adjacent to the membrane. We distribute the polymerases into
% a square that is twice the diameter of this circle and then expand it to
% the correct dimensions, defined by the expansion factor (efact)

% expansion factor - i.e. radius of central disc in nm (historical)
efact = rdisc;
% call pdistrib and pad the interaction radii with an extra 2 nm 
[x,y] = pdistrib(N,(rt+2)/(2*efact));

% expand the polymerase zone to cover physiological search disc
x=2*efact*x;
y=2*efact*y;
% calculate the radial distance of each polymerase from origin
rpol=sqrt(x.*x+y.*y);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%% count polymerases within the circle %%%%%%%%%%%%%%%%%%%%%%%%%%
pcount = 0;
for jj=1:4*N
    if rpol(jj) < rdisc
        pcount = pcount+1;
    end
end
pcount
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% initialize some variables
m=ones(4*N,1);      % initial state of polymerases is loaded
mocc=zeros(4*N,1);  % average occupancy of each polymerase over entire run
%mvt=zeros(nt,1);   % follow the total occupancy of polymerases over time
L=zeros(size(t));   % initial filament length

% calculate the 1-dimensional distance step, delta. IMPORTANT
delta = sqrt(2*Df*dt);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% pre-equilibrate the polymerases for some fraction of the simulation time
% set the pre-equil tip positions to zero
xp0=0;
xp1=0;
yp0=0;
yp1=0;              

% monitor collision dynamics
pcoll0 = 0;     % collision condition (1 = in contact)
pcoll1 = 0;     % old collition condition (1 = previously in contact)

%for j=1:floor(nt/5)
% currently equilibrates for twice the simulation time
for j=1:2*nt
    % take steps in x- and y- directions
    xp1=xp0-dt*k*xp0+delta*randn; % step in the x direction
    yp1=yp0-dt*k*yp0+delta*randn; % step in the y direction

    % check whether we hit a polymerase and deal with the consequences
    for jj=1:4*N
        ra=rand; 
        if m(jj)==0 && km*dt>ra 
            m(jj)=1; % monomer arrives
        elseif m(jj)==0 && km*dt<ra 
            m(jj)=0; % or doesn't arrive
        elseif m(jj)==1 && ((xp1-x(jj))^2+(yp1-y(jj))^2)<rt^2 
            % We hit a polymerase! Set the collision detector
            pcoll0 = 1;
            ra = rand;
            if ra < phi && pcoll1 == 0  % you get ONE bite at the apple
                m(jj)=0;
                % filament grabs monomer
            else
                m(jj)=1;
                % denied!
            end
        else 
            m(jj)=m(jj); 
            % filament misses polymerase. Don't change anything
        end
    end

    % reset/update the collision conditions
    pcoll1=pcoll0;
    pcoll0=0;

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % update the filament tip position
    xp0=xp1;
    yp0=yp1;
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Now, having pre-equilibrated the polymerases we grow the filament
% set the starting tip position to be the last position from pre-equil
xt(1)=xp1;
yt(1)=yp1;

% initialize rms
rms = 0;

% keep track of collisions and transfers
phitC = 0;      % running hit counter
pcollC = 0;     % running collision counter
pcoll0 = 0;     % collision condition (1 = in contact)
pcoll1 = 0;     % old collition condition (1 = previously in contact)

for j=1:nt-1
    % take step
    xt(j+1)=xt(j)-dt*k*xt(j)+delta*randn; % step in the x direction
    yt(j+1)=yt(j)-dt*k*yt(j)+delta*randn; % step in the y direction

    % put a provisional value into the filament length vector
    L(j+1)=L(j);
    
    % check whether we hit a polymerase and deal with the consequences
    for jj=1:4*N
        ra=rand; 
        if m(jj)==0 && km*dt>ra 
            m(jj)=1; % monomer arrives
        elseif m(jj)==0 && km*dt<ra 
            m(jj)=0; % or doesn't arrive
        elseif m(jj)==1 && ((xt(j+1)-x(jj))^2+(yt(j+1)-y(jj))^2)<rt^2 
            % We hit a polymerase! Set the collision detector
            pcoll0 = 1;
            % count the hit but only if we weren't in contact last round
            phitC = phitC + 1 - pcoll1;
            % count all the time steps spent in contact with a polymerase
            pcollC = pcollC + 1;
            ra = rand;
            if ra < phi && pcoll1 == 0  % you get one bite at the apple
                % filament grabs monomer
                L(j+1)=L(j)+1; 
                % polymerase loses a monomer
                m(jj)=0;
            else
                m(jj)=1;
                % denied!
            end            
        else 
            m(jj)=m(jj); 
            % filament misses polymerase. Don't change anything
        end
        % add to the average of the current polymerase
        mocc(jj)=mocc(jj)+m(jj);
    end

    % reset the collision conditions
    pcoll1=pcoll0;
    pcoll0=0;
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % % update the xp1 and yp1 values (not necessary)
    % xp1 = xt;
    % yp1 = yt;
end

% normalize the occupancies
mocc=mocc./nt;

% calculate the RMS tip displacement (quality control)
rms=sqrt((xt'*xt+yt'*yt)/(nt-1));
%rms

% % troubleshooting to make sure that only phi*collisions count for elong.
% phitC/pcollC
% L/phitC

return 
end

function [xo,yo] = pdistrib(Ntarg,Rpack)
% distribute targets in a square twice the width of the central disc
% Ntarg - is the number of targets to distribute in a unit area square
% Rpack - is the minimum packing distance between target centers

% initialize outputs
xo = zeros(4*Ntarg,1);
yo = zeros(4*Ntarg,1);

for i=1:4*Ntarg
    % preset tdist to zero
    overlap=1;
    while overlap==1
        % pick uniformly distributed random positions for x and y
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