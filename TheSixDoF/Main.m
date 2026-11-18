function outputStruct = Main(rocket, env, settings)
% PSP FLIGHT DYNAMICS:
%
% Title: MainRK4
% Author: Hudson Reynolds - Created: 9/21/2024
% Last Modified: 6-20-2025
%
% Description: This is the overarching function that runs the 6-DoF,
% calling all neccesary functions to run the simulation. The overarching
% simulation structure uses an RK4 structure using ODE45.
%
% Inputs: Changes to the simulation are made by changing simulation
% settings
%
% Outputs:
% Graph, value, and file outputs. See subfunctions for specific outputs.


% ---------------- KNOWN ISSUES (WIP) ----------------------------------------

% post apogee attitude dynamics are not fully finished, attitude in this
% regime is likely incorrect
%
% non-zero AoA calculations for lift and drag need better modeling
%
% Monte Script is not up to date with main.


%---------------- Sensor Definition ------------------------------------------

% % Make a really bad altimeter for testing
% altimeter = Sensor.Altimeter("Altimeter", 0.25, 20^2,.5, 5, .01);
% 
% % Make a GPS with measurement update:
% gps = Sensor.GNSS("GPS",2, 3^2, .1, 0);
% 
% % Make a magnetometer:
% mag = Sensor.Magnetometer("Mag",0.01,0,0,0);
% 
% Make a gyroscope:
% gyro = Sensor.Gyroscope("Gyro",.25,1e-4,.005,.01,0);

% create a time array to span the simulation time. Use 500s or more
% w/ recovery on.The code will self-terminate after reaching end
% condition.

components = values(rocket.ComponentList);

if strcmpi('burnout', settings.EndCondition)
    time = rocket.BurnTime;
elseif ~isnan(str2double(settings.EndCondition))
    time = round(str2double(settings.EndCondition),1);
else
    time = 400;
end

arrayLength = (time / settings.Timestep);
tspan = linspace(0,time,arrayLength+1);

% set the initial position in ENU frame(x,y,z). Accounts for starting elevation.
pos = [0;0;env.Elevation];

% set the initial velocity in ENU frame (xdot,ydot,zdot).
vel = [0;0;0];

% initial angle (z angle, y angle, x angle) - following 3-2-1 sequence
% 1 deg yaw perturbation to excite attitude dynamics
angleVector = [1*pi/180; -pi/2; 0];

% initial rotation rate (x rate, y rate, z rate)
omega = [0;0;0];

% initalize the quaternion based on the euler angle input:
quatVector = eul2quat(angleVector.', "ZYX").';

% initial state vector
Init = [pos;vel;omega;quatVector];

% import aerodynamics data
rasData = rocket.AeroData;

% import wind data (prefer Open-Meteo via env, fallback to parser)
if (isstruct(env) && isfield(env,'WindData')) || (isobject(env) && isprop(env,'Wind'))
    windData = env.Wind;   % [alt_m, speed_mps, dir_rad]
else
    windData = wind.parseWind();
end


% import atmosphere;
atmosphere = env.Atmosphere;

% create an array of the center of mass, mass, and moment of inertia of the
% rocket
[totMass, totCoM, MoI] = VariableCoMMoI(rocket);

% additional options for RK4 (stop after reaching final condition)
opt = odeset('Events', @(tspan, Init) stoppingCondition(tspan, Init, settings.EndCondition, env), ...
    'RelTol', settings.relTol, 'AbsTol', settings.absTol);

%---------------- Run the RK4 Integration ----------------------------------
tic;
[timeArray, out] = ode45(@(time,input) RK4Integrator(time,input,atmosphere, ...
    totCoM,totMass,MoI,windData, rocket, settings, env), tspan, Init, opt);
toc;

%% Outputs:

% create a struct which contains all of the output information:
outputStruct = struct;
outputStruct.time = timeArray;
outputStruct.figHandles = {};

% Always parse the state vector so the struct is useful even without plots
out = real(out);
outputStruct.pos   = out(:,1:3);
outputStruct.vel   = out(:,4:6);
outputStruct.omega = out(:,7:9);
outputStruct.quat  = out(:,10:13);

% output additional arrays from the integrator
for k = 1:numel(timeArray)
    [~, outputStruct.mach(k,1), outputStruct.AoA(k,1), outputStruct.accel(k,:), ...
        outputStruct.cD(k,:), moment(k,:), outputStruct.gravForce(k,:), outputStruct.thrustForceEarth(k,:), outputStruct.dragForce(k,:), outputStruct.liftForce(k,:)] = RK4Integrator(timeArray(k), out(k,:), ...
        atmosphere,totCoM, totMass, MoI, windData, rocket, settings, env);
end
outputStruct.AoA = real(outputStruct.AoA);

if settings.Outputs == true
    posArray  = outputStruct.pos;
    velArray  = outputStruct.vel;
    omega     = outputStruct.omega;
    quatArray = outputStruct.quat;

    % convert to lat and long for plotting on map:
    E = wgs84Ellipsoid;
    [lats,longs, ~] = enu2geodetic(out(:,1),out(:,2),out(:,3),env.LatLong(1),env.LatLong(2),E.SemimajorAxis,E);


    uif = uifigure;
    g = geoglobe(uif);
    
    geoplot3(g, lats, longs, out(:,3), 'r-', LineWidth= 1)
    campos(g,env.LatLong(1)-0.1,env.LatLong(2)-0.1,15000)
    campitch(g,-30)
    camheading(g,45)
    

    % find end conditions for graphs / animations
    endTime = length(outputStruct.AoA) * settings.Timestep;

    % grab parameters at max Q and off the rail
    [maxVel, maxIndex] = max(out(:,4));
    maxqAccel = outputStruct.accel(maxIndex,1);
    maxqpos = posArray(maxIndex,1);
    outputStruct.maxqIndex = maxIndex;
    outputStruct.maxqAccel = maxqAccel;

    machTable = rasData(1:300,1);
    cdTable = rasData(1:300,3);
    maxqMach = outputStruct.mach(maxIndex);
    outputStruct.maxqMach = maxqMach;
    [~, maxqMachIndex] = min(abs(machTable-maxqMach));
    maxqCD = cdTable(maxqMachIndex);
    outputStruct.maxqCD = maxqCD;

    % [~, railIndex] = min(abs(posArray(1:100,1)-env.railHeight));
    % railVel = out(railIndex,4);
    % railAccel = outputStruct.accel(railIndex,1);
    % 
    % railMach = outputStruct.mach(railIndex);
    % [~, railMachIndex] = min(abs(machTable-railMach));
    % railCD = cdTable(railMachIndex);

    apogee = max(posArray(:,1));

    % fprintf("\nParameters at Max Q:\n")
    % fprintf(" Velocity: %.2f m/s\n Mach: %.3f\n Acceleration: %.3f m/s^2\n Drag Coefficient: %.4f\n",maxVel, maxqMach, maxqAccel, maxqCD);
    % fprintf("Off-Rail Parameters:\n")
    % fprintf(" Velocity: %.2f m/s\n Mach: %.3f\n Acceleration: %.3f m/s^2\n Drag Coefficient: %.4f\n",railVel, railMach, railAccel, railCD);
    % fprintf("Rocket Apogee (AMSL): %.2f m\n", apogee)
    % fprintf("Rocket Apogee (AGL): %.2f m\n", apogee - env.Elevation)

    

    %% Plotting:

    colorlist = ["#ff595e", "#ff924c", "#ffbe0b", "#8ac926", "#1982c4", "#6a4c93", "#06402B"];
    figHandles = {};

    % Earth Frame XYZ position:
    fh = figure; fh.Name = 'CartesianElements';
    figHandles{end+1} = fh;

    subplot(2,1,1)
    hold on
    plot(timeArray, posArray(:,1), 'Color', colorlist(1));
    plot(timeArray, posArray(:,2), 'Color', colorlist(2));
    plot(timeArray, posArray(:,3), 'Color', colorlist(3));

    xlim([0, endTime]);
    title("Rocket Position in Earth Frame")
    xlabel("Time (s)")
    ylabel("Position [m]")
    legend("$X$","$Y$","$Z$")
    grid on
    hold off


    subplot(2,1,2)
    hold on
    plot(timeArray, velArray(:,1), 'Color', colorlist(4), 'LineStyle','-');
    plot(timeArray, velArray(:,2), 'Color', colorlist(5), 'LineStyle','-');
    plot(timeArray, velArray(:,3), 'Color', colorlist(6), 'LineStyle','-');
    xlabel("Time (s)")
    title("Rocket Velocity in Earth Frame")
    ylabel("Velocity [m/s]")
    legend("$V_x$", "$V_y$", "$V_z$");
    grid on

    %print(hfig,fname,'-dpdf','-painters','-fillpage')
    %print(hfig,fname,'-dpng','-r00')

    % Euler Angles:
        eulerAngles = quat2eul(quatArray,"ZYX");
        fh = figure; fh.Name = 'EulerAngles'; figHandles{end+1} = fh;
        plot(timeArray, eulerAngles);
        xlim([0,endTime]);
        title("Euler Angles: 3-2-1")
        xlabel("Time (s)")
        ylabel("Euler Angles")
        legend('psi', 'theta', 'phi');

    gyroObj = [];
    for i = 1:numel(components)
        c = components{i};
        if isa(c, 'Gyroscope')
            gyroObj = c;
            break
        end
    end


    % Gyroscope plot
    if ~isempty(gyroObj)
        omegaTrue = outputStruct.omega;
        omegaMeas = gyroObj.GyroscopeMeasurement(omegaTrue, settings.Timestep);
        gyroObj.plotMeasurementHistory(timeArray, omegaTrue, omegaMeas);
        fh = gcf; fh.Name = 'Gyroscope'; figHandles{end+1} = fh;
    end


    % Angle of Attack:
    fh = figure; fh.Name = 'AngleOfAttack'; figHandles{end+1} = fh;
    plot(timeArray, outputStruct.AoA);
    xlim([0,endTime]);
    title("Angle of Attack")
    xlabel("Time (s)")
    ylabel("Angle of Attack [deg]")

    % Mach Number vs Time:
    fh = figure; fh.Name = 'MachNumber'; figHandles{end+1} = fh;
    plot(timeArray, outputStruct.mach, 'Color', colorlist(1));
    xlim([0, endTime]);
    title("Mach Number vs Time")
    xlabel("Time (s)")
    ylabel("Mach Number")
    grid on

    % Rocket Trajectory Plot:
    fh = figure; fh.Name = 'Trajectory3D'; figHandles{end+1} = fh;
    plot3(posArray(1:int32(endTime / settings.Timestep),1), posArray(1:int32(endTime / settings.Timestep),2), posArray(1:int32(endTime / settings.Timestep),3))
    % plot3(posArray(1:endTime / dt,3), posArray(1:endTime / dt,2), zeros(endTime / dt), '--')
    % plot3(posArray(1:endTime / dt,3), zeros(endTime / dt), posArray(1:endTime / dt,1), '--')
    % plot3(zeros(endTime / dt), posArray(1:endTime / dt,2), posArray(1:endTime / dt,1), '--')
    view(43,24);
    xlabel('Dist North (m)');
    ylabel('Dist East (m)');
    zlabel('Height (m)');
    axis equal;
    grid minor;

    % moment plot
    fh = figure; fh.Name = 'Moments'; figHandles{end+1} = fh;
    plot(timeArray, moment)
    legend('x','y','z')

    
    accelObj = [];
    for i = 1:numel(components)
        c = components{i};
        if isa(c, 'Accelerometer')
            accelObj = c;
            break
        end
    end
    % Accelerometer plot
    if ~isempty(accelObj)
        accelTrue = outputStruct.accel;
        accelMeas = accelObj.AccelerometerMeasurement(accelTrue, settings.Timestep);
        accelObj.plotMeasurementHistory(timeArray, accelTrue, accelMeas)
        fh = gcf; fh.Name = 'Accelerometer'; figHandles{end+1} = fh;
    end

    


    outputStruct.figHandles = figHandles;

    if settings.RotationVis == true
        % run the rotation visualizer script
        playbackSpeed = 3;
        quatArray = quatArray';
        posArray = posArray';

        RotationsVisualizer(posArray, quatArray, timeArray, endTime, settings.Timestep, playbackSpeed, 0);

        %% csv outputs:

        %output = horzcat(timeArray, outputStruct.mach);

        %writematrix(output, 'Outputs/MachTime.csv')
    end
end

end