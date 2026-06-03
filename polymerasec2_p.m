function [tsm,MSDsm,rpol,mocc] = polymerasec2_p(do,rdisc,rt,k,Df,km,phi)
% this version of polymerase() has physically meaningful parameter values
% it also plots all the resuls, so it is not suitable for multiple calls
% from another program

% N - number of polymerases (on average) to put in the central disc
% rt - radius of interaction around polymerase (nm)
% k - effective elastic spring constant for filament
% Df - diffusion coef for filament tip (µm^2/sec)
% km - rate of monomer arrival to polymerase (sec-1)

% t - time vector
% L - filament length vector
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

% Time %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% set up the time vector (CAUTION: dt limits maximum polymerization rate)
tend=0.1;
%tend=5e-2;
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

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Now, having pre-equilibrated the polymerases we grow the filament
% set the starting tip position to be the last position from pre-equil
xt(1)=xp1;
yt(1)=yp1;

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

    % % record the occupancy of the polymerases
    % mvt(j) = sum(m)/length(m);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Clean-up and quality control %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% normalize the occupancies
mocc=mocc./nt;

% calculate the RMS tip displacement (quality control)
% rms=sqrt((xt'*xt+yt'*yt)/(nt-1));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Calculate MSD versus time %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
n_iter = floor(6*(rdisc^2/(4*Df))/dt);
[MSD,tMSD] = calc_msd(xt, yt, dt, n_iter);
% here is the REAL rms
rms2 = sqrt(max(MSD))
% make smaller versions of t and MSD (tsm/MSDsm) for output/plotting
indsm = [1:30]';
indsm = floor(length(MSD)/30).*indsm;
indsm = floor(indsm);

tsm = tMSD(indsm);
tsm = [0 tsm];
MSDsm = MSD(indsm);
MSDsm = [0 MSDsm];
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% begin plotting block
subplot(2,2,1)
% tiledlayout(2,2);
% nexttile
% figure(1)
hold on
% show tip trajectory
plot(xt(1:plength),yt(1:plength),'Color',[0.1 0.1 0.1]) 
axis equal
% pretty up the graph
box on
set(gca,'FontSize',18, 'FontName', 'Arial','LineWidth',2)
% throw on some labels
title('filament tip random walk','FontSize',24)
xlabel('x-position (nm)','FontSize',24)
ylabel('y-position (nm)','FontSize',24)
% see all the polymerases at the right size
for i=1:4*N
    rectangle('Position',[x(i)-rt y(i)-rt 2*rt 2*rt],'Curvature',[1 1],'FaceColor',[1.0 0.4 0.4]);
end
% overlay the average RMS displacement of the tip
rectangle('Position',[-rms2 -rms2 2*rms2 2*rms2],'Curvature',[1 1],'EdgeColor','c','LineStyle','--','LineWidth',3);
hold off


subplot(2,2,2)
% nexttile
% figure(2)
% calculate expected relaxation curve
Mfit = (rdisc^2)*(1-exp(-tsm./5e-5));
% convert time to microseconds for plotting
tsm = 1000000*tsm;
plot(tsm,Mfit,"color","red","LineWidth",2)
hold on
plot(tsm,MSDsm,"ok","MarkerFaceColor","black","MarkerSize",7);
hold off
% pretty up the graph
box on
set(gca,'FontSize',18, 'FontName', 'Arial','LineWidth',2)
% throw on some labels
title('MSD of filament tip','FontSize',22)
xlabel('time (µsec)','FontSize',22)
ylabel('MSD of tip (µm2)','FontSize',22)
hold off

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% inset the histogram %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% N.B. - this line plots the histogram of x-positions in trajectory 
% Format: [left_dims, bottom_dims, width, height]
insetAxes = axes('Position', [0.7, 0.623, 0.18, 0.19]); 
box on
histogram(insetAxes, xt,'FaceColor', 'b', 'FaceAlpha', 0.5); 
% if this is not an inset but a standalone, use the code below
% histogram(xt);
% pretty up the graph
% box on
% set(gca,'FontSize',18, 'FontName', 'Arial','LineWidth',2)
% % throw on some labels
% title('histogram of tip positions','FontSize',24)
% xlabel('x position (nm)','FontSize',24)
% %xlabel('radial displacement (nm)','FontSize',18)
% ylabel('frequency','FontSize',24)
%%%%%%%%%%%%%%%%

subplot(2,2,3)
%nexttile
% figure(3)
hold on
% see a ghost of the tip trajectory
plot(xt(1:plength),yt(1:plength),'Color',[0.95 0.95 0.95]) 
axis equal
% pretty up the graph
box on
set(gca,'FontSize',18, 'FontName', 'Arial','LineWidth',2)
% throw on some labels
title('polymerase occupancy','FontSize',24)
xlabel('x-position (nm)','FontSize',24)
ylabel('y-position (nm)','FontSize',24)
% overlay the average RMS displacement of the tip
rectangle('Position',[-rms2 -rms2 2*rms2 2*rms2],'Curvature',[1 1],'EdgeColor',[0.2 0.2 0.8],'LineStyle','--','LineWidth',3);
% see all the polymerases at the right size
cmap=colormap(hot(64));
for i=1:4*N
    mocc_min = min(mocc);
    mocc_range = 1-mocc_min;
    mocc_color = 1+floor(((mocc(i)-mocc_min)/mocc_range)*64);
    rectangle('Position',[x(i)-rt y(i)-rt 2*rt 2*rt],'Curvature',[1 1],'FaceColor',cmap(mocc_color,:));    
end
m1=ceil(mocc_min*10)/10;
mbot=(m1-mocc_min)/(1-mocc_min);
% label the color bar
mvect=zeros(floor(10*(1-m1)+1),1);
mvect(1)=mbot;
%mnames=cell(10*(1-m1)+1,1);
mnames=cell(cast(10*(1-m1)+1,"uint8"),1);
mnames{1}=num2str(m1);
for i=1:10*(1-m1)
    mvect(i+1)=mbot+i*(1-mbot)/(10*(1-m1));
    mnames{i+1}=num2str(m1+i*0.1);
end
c=colorbar('Ticks',mvect,'TickLabels',mnames,'FontSize',24);
% c=colorbar('Ticks',[mbot,1],'TickLabels',{num2str(m1),'1.0'});
c.Label.String = 'average occupancy';
c.Label.FontSize = 24;
hold off

subplot(2,2,4)
% nexttile
% figure(5)
plot(t,L,"LineWidth",2) % see the elogation record for the filament
% pretty up the graph
box on
set(gca,'FontSize',18, 'FontName', 'Arial','LineWidth',2)
% throw on some labels
title('filament elongation','FontSize',24)
xlabel('time (sec)','FontSize',24)
ylabel('filament length','FontSize',24)


% make the figure bigger!
set(gcf, 'Units', 'Normalized', 'OuterPosition', [0, 0, 1, 1]);

% end plotting block
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

return 
end

function [M, T] = calc_msd(X, Y, dt, n_iter)
    % The function returns a vector of MSD values 
    % and a vector of corresponding time points.

    % number of points in the dataset
    np = length(X);

    % adjust n_iter if needed
    if (n_iter == 0 || n_iter > np - 1)
        n_iter = np - 1;
    end

    % initialize vectors
    M = zeros(1, n_iter - 1);
    T = zeros(1, n_iter - 1);

    % fill time vector
    for i = 1:(n_iter - 1)
        T(i) = dt * (i - 1);
    end

    % calculate MSD
    for i = 1:(n_iter - 1)
        tot = 0;
        for j = 1:(np - i)
            tot = tot + (X(j) - X(j + i))^2 + (Y(j) - Y(j + i))^2;
        end
        M(i) = tot / (np - i);
    end

    % % plot result
    % figure;
    % plot(T, M,"color","black","LineWidth",2);
    % xlabel('Time');
    % ylabel('MSD');
    % title('Mean Squared Displacement');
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