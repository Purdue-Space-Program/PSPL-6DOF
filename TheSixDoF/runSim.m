function runSim(rocket, aeroPath)
%RUNSIM  Run the 6DoF for a built rocket and write results to Outputs/.
%
%  Behaviour:
%    - Always computes CoM/MoI via VariableCoMMoI if propellant masses and
%      burn time are set (no NaN).
%    - Runs the full 6DoF only when aero data is also available.
%    - Writes a summary text file to Outputs/<rocket.Name>.txt regardless.

hasAero   = ~isempty(aeroPath) && isfile(aeroPath) && ~isempty(rocket.AeroData);
hasMass   = ~isnan(rocket.TotalMass);

% Pull burn time from the Engine component
burnTime = NaN;
comps = values(rocket.ComponentList);
for k = 1:numel(comps)
    if isa(comps{k}, 'PropulsionSystem')
        burnTime = comps{k}.BurnTime;
        break
    end
end
hasBurn = ~isnan(burnTime);

canMassProp = hasMass && hasBurn;
canRunSim   = canMassProp && hasAero;

%% ── Readiness ────────────────────────────────────────────────────────────
fprintf('\n%s\n', rocket.Name)
fprintf('  Wet mass set:   %s\n', yn(hasMass))
fprintf('  Burn time set:  %s\n', yn(hasBurn))
fprintf('  Aero data:      %s\n', yn(hasAero))
fprintf('  → CoM/MoI:      %s\n', yn(canMassProp))
fprintf('  → Full 6DoF:    %s\n\n', yn(canRunSim))

massProps  = [];
simOut     = [];
env        = [];

%% ── Mass properties ──────────────────────────────────────────────────────
if canMassProp
    fprintf('  Computing mass properties...\n')
    [totMass, CoM, MoI, ~] = VariableCoMMoI(rocket);
    massProps = struct('totMass', totMass, 'CoM', CoM, 'MoI', MoI);
end

%% ── Full 6DoF ────────────────────────────────────────────────────────────
if canRunSim
    env = Environment(35.3474, -117.8091);
    env.Elevation = 627.91;
    env.Date      = datetime('now', 'TimeZone', 'UTC');
    % Select date format
    % env.Date      = datetime(Y, M, D, H, MI, S, 'TimeZone', 'UTC');
    env.Date      = datetime(2026, 11, 30, 01, 46, 0, 'TimeZone', 'UTC');
    env = env.getLocalWeather();
    fprintf('  [Weather] Wind @ 3 km: %.1f m/s  |  Wind @ 10 km: %.1f m/s\n', ...
        norm(interp1(env.Wind(:,1), env.Wind(:,2:3),  3000, 'linear', 'extrap')), ...
        norm(interp1(env.Wind(:,1), env.Wind(:,2:3), 10000, 'linear', 'extrap')));

    s = IntegratorSettings('apogee', 0.1, 'medium');
    s.Outputs     = true;
    s.RotationVis = true;
    s.Wind        = true;

    clear RK4Integrator  % reset persistent drogue state between runs
    fprintf('  Running 6DoF...\n')
    simOut = Main(rocket, env, s);
end

%% ── Write output ─────────────────────────────────────────────────────────
outDir = 'Outputs';
if ~isfolder(outDir); mkdir(outDir); end
outFolderDir = fullfile(outDir, char(rocket.Name));
if ~isfolder(outFolderDir); mkdir(outFolderDir); end
outPath = fullfile(outFolderDir, char(rocket.Name) + ".txt");

fid = fopen(outPath, 'w');
fprintf(fid, '%s\n', rocket.Name);
fprintf(fid, 'Generated: %s\n', datestr(now, 'yyyy-mm-dd HH:MM'));
fprintf(fid, 'Environment date: %s\n\n', datestr(env.Date, 'yyyy-mm-dd HH:MM:SS'))

fprintf(fid, '── GEOMETRY ─────────────────────────────────\n');
fprintf(fid, '  Total length : %.4f m  (%.2f in)\n', rocket.TotalLength, rocket.TotalLength/0.0254);
fprintf(fid, '  Outer dia    : %.4f m  (%.2f in)\n', rocket.OuterDiameter, rocket.OuterDiameter/0.0254);
fprintf(fid, '  Wet mass     : %.3f kg  (%.2f lbm)\n\n', rocket.TotalMass, rocket.TotalMass/0.45359237);

if ~isempty(massProps)
    fprintf(fid, '── MASS PROPERTIES ──────────────────────────\n');
    fprintf(fid, '  Initial CoM_x (from nose) : %.4f m  (%.2f in)\n', massProps.CoM(1,2), massProps.CoM(1,2)/0.0254);
    fprintf(fid, '  Burnout CoM_x (from nose) : %.4f m  (%.2f in)\n', massProps.CoM(end,2), massProps.CoM(end,2)/0.0254);
    fprintf(fid, '  Initial Ixx               : %.4f kg·m²\n', massProps.MoI(1,2));
    fprintf(fid, '  Initial Iyy               : %.4f kg·m²\n', massProps.MoI(1,3));
    fprintf(fid, '  Initial Izz               : %.4f kg·m²\n', massProps.MoI(1,4));
    fprintf(fid, '  Burn time                 : %.2f s\n\n', burnTime);

    % Write full CoM/MoI time series to CSV
    csvPath = fullfile(outFolderDir, char(rocket.Name) + "_MassProps.csv");
    header = {'t_s','CoM_x_m','CoM_y_m','CoM_z_m','Ixx','Iyy','Izz'};
    data   = [massProps.CoM, massProps.MoI(:,2:4)];
    writematrix(data, csvPath);
    fprintf(fid, '  Full CoM/MoI time series → %s\n\n', csvPath);
else
    fprintf(fid, '[CoM/MoI not computed — fill in propellant masses and burn time]\n\n');
end

if ~isempty(simOut)
    elev = 627.91;

    % Dynamic pressure at each timestep
    speeds   = vecnorm(simOut.vel, 2, 2);
    simOut.maxVel = max(speeds);
    rho_isa  = interp1(env.Atmosphere(:,1), env.Atmosphere(:,5), simOut.pos(:,3), 'linear', 'extrap');
    q_flight = 0.5 * rho_isa .* speeds.^2;
    [maxQ, maxQIdx] = max(q_flight);
    simOut.maxQ = maxQ;
    rho_at_maxQ = rho_isa(maxQIdx);
    simOut.rho_at_maxQ = rho_at_maxQ;
    AoA_at_maxQ = simOut.AoA(maxQIdx);
    simOut.aoa_at_maxQ = AoA_at_maxQ;
    t_maxQ      = simOut.time(maxQIdx);
    accel_at_maxQ = vecnorm(simOut.accel(maxQIdx - 1,:));
    simOut.massProps = massProps;
    simOut.maxQAltitude = simOut.pos(maxQIdx,3);

    %maxqAccelBody = RotationMatrix(simOut.accel(maxQIdx - 1).', simOut.quat(maxQIdx - 1).', 0);
    
    % Begin Random plots
    % disp("here");
    % disp([0 1 2]);
    % disp(simOut.quat(maxQIdx - 1));

    simOut.accel_at_maxQ = accel_at_maxQ;
    fh = figure; fh.Name = 'AccelerationComponents'; simOut.figHandles{end+1} = fh;
    plot(simOut.time, simOut.accel)
    grid on
    xlabel("Time [s]"); ylabel("Acceleration (m/s^2)")
    title("Acceleration Components vs Time")
    legend("x-acceleration", "y-acceleration", "z-acceleration")

    fh = figure; fh.Name = 'AccelerationMagnitude'; simOut.figHandles{end+1} = fh;
    plot(simOut.time, vecnorm(simOut.accel, 2, 2) / 9.81)
    grid on
    xlabel("Time [s]"); ylabel("Acceleration [g]")
    title("Acceleration (magnitude) vs time")
    
    fh = figure; fh.Name = 'DynamicPressure'; simOut.figHandles{end+1} = fh;
    plot(simOut.time, q_flight)
    title("Dynamic Pressure vs time")
    xlabel("Time [s]"); ylabel("Dynamic pressure [Pa]")
    grid on

    fh = figure; fh.Name = 'AirDensity'; simOut.figHandles{end+1} = fh;
    plot(simOut.time, rho_isa)
    xlabel("Time [s]"); ylabel("Air density [kg/m^3]")
    title("Air Density vs Time")
    grid on
    
    fh = figure; fh.Name = 'Weight'; simOut.figHandles{end+1} = fh;
    plot(simOut.time, vecnorm(simOut.gravForce,2,2))
    xlabel("Time [s]"); ylabel("Gravity force vector")
    title("Gravity force vs time")
    grid on
    
    fh = figure; fh.Name = 'ThrustForceEarth'; simOut.figHandles{end+1} = fh;
    plot(simOut.time, vecnorm(simOut.thrustForceEarth,2,2))
    xlabel("Time [s]"); ylabel("Thrust force Earth")
    title("Thrust force Earth vs time")
    grid on
    
    fh = figure; fh.Name = 'DragForce'; simOut.figHandles{end+1} = fh;
    plot(simOut.time, vecnorm(simOut.dragForce,2,2))
    xlabel("Time [s]"); ylabel("Drag force")
    title("Drag force vs time")
    grid on
    
    fh = figure; fh.Name = 'LiftForce'; simOut.figHandles{end+1} = fh;
    plot(simOut.time, vecnorm(simOut.liftForce,2,2))
    xlabel("Time [s]"); ylabel("Lift force vector")
    title("Lift force vs time")
    grid on

    fh = figure; fh.Name = 'Wind'; simOut.figHandles{end+1} = fh;
    windvel = vecnorm(env.Wind(:,2:3),2,2); % m/s
    altitudes = env.Wind(:,1); % m
    plot(windvel, altitudes)
    xlabel("Wind Velocity [m/s]"); ylabel("Altitude [m]")
    title("Altitude vs Wind Velocity")
    grid on

    fh = figure; fh.Name = 'TWR'; simOut.figHandles{end+1} = fh;
    plot(simOut.time, vecnorm(simOut.thrustForceEarth,2,2) ./ abs(simOut.gravForce(:,3)))
    xlabel("Time [s]"); ylabel("TWR")
    title("TWR vs time")
    grid on

    fh = figure; fh.Name = 'Thrust'; simOut.figHandles{end+1} = fh;
    plot(simOut.time, vecnorm(simOut.thrustForceEarth,2,2))
    xlabel("Time [s]"); ylabel("Thrust [N]")
    title("Thrust vs time")
    grid on
    % End Random plots

    fprintf(fid, '── 6DoF RESULTS ─────────────────────────────\n');
    apogee_m  = max(simOut.pos(:,3)) - elev;
    fprintf(fid, '  Apogee AGL     : %.1f m  (%.0f ft)\n', apogee_m, apogee_m/0.3048);
    fprintf(fid, '  Max velocity   : %.2f m/s  (%.0f ft/s)\n', max(speeds), max(speeds)/0.3048);
    fprintf(fid, '  Max Mach       : %.3f\n',     max(simOut.mach));
    fprintf(fid, '  Max-Q          : %.1f Pa  (%.2f psi)  (t = %.2f s)\n', maxQ, maxQ/6894.76, t_maxQ);
    fprintf(fid, '  AoA at Max-Q   : %.4f deg\n', AoA_at_maxQ);
    fprintf(fid, '  Accel at Max-Q Index: %.4f m/s^2\n', accel_at_maxQ);
    fprintf(fid, '  Accel at Max-Q Main: %.4f m/s^2\n', simOut.maxqAccel);
    fprintf(fid, '  MaxQ Index calc: %.0f\n', maxQIdx);
    fprintf(fid, '  Air Density MaxQ: %.4f\n', rho_at_maxQ);
    fprintf(fid, '  Altitude at MaxQ: %4f\n', simOut.maxQAltitude);
    fprintf(fid, '  Wind at MaxQ: %4f\n', windvel(maxQIdx));
    %fprintf(fid, '  Acceleration vector Max Q: [%g, %g, %g]\n', maxqAccelBody(1), maxqAccelBody(2), maxqAccelBody(3));

    % Write Mach vs time CSV
    machCsvPath = fullfile(outFolderDir, char(rocket.Name) + "_Mach.csv");
    writematrix([simOut.time, simOut.mach], machCsvPath);
    fprintf(fid, '  Mach vs time   → %s\n', machCsvPath);
else
    fprintf(fid, '[6DoF not run — fill in engine params and provide RASAero CSV]\n');
end

fclose(fid);
fprintf('  Results → %s\n', outPath)

%% ── Save figures ─────────────────────────────────────────────────────────
if ~isempty(simOut) && isfield(simOut, 'figHandles') && ~isempty(simOut.figHandles)
    figDir = fullfile(outDir, char(rocket.Name));
    if ~isfolder(figDir); mkdir(figDir); end
    for k = 1:numel(simOut.figHandles)
        fh = simOut.figHandles{k};
        if ~isvalid(fh); continue; end
        fname = fh.Name;
        if isempty(fname); fname = sprintf('fig%d', k); end
        exportgraphics(fh, fullfile(figDir, [fname '.png']), 'Resolution', 150);
    end
    fprintf('  Figures  → %s/\n', figDir)
end
save('outputData.mat', 'simOut');

end

function s = yn(b)
    if b; s = 'YES'; else; s = 'no'; end
end