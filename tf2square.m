function [map_norm] = tf2square(data,solarRadius,u_center,v_center, phi_steps, theta_steps)
    % This takes the array of data from the fits file and composes two seperate
    % arrays called "row" and "col". These are effectively 2 arrays with the
    % row numbers and column numbers of every pixel co-ordinate of the original
    % fits file. 
    [row, col]=(ndgrid(1:size(data,1),1:size(data,2)));
    
    %This takes all the intensity values from the data and organises them all
    %into a single column that will line the corresponding values up with its
    %corresponding row and column number.
    
    % x - 2048.5, 2048.5 - y is done to centre the data properly.
    
    u_centered = col - u_center;
    v_centered = row - v_center;
    
    %This defines the x and y transformed co-ordinate arrays as an array of
    %zeroes so that they can be iterated on in the transform for loop.
    phi_trans = NaN(size(v_centered,1), size(v_centered,2));
    theta_trans = NaN(size(u_centered,1), size(u_centered,2));
    % z_trans = zeros(size(u_centered,1), size(u_centered,2));
    
    z_heeq = zeros(size(v_centered,1), size(v_centered,2)); 
    % Defines heliocentric co-ordinates for the Z axis.
        
    z_sq = solarRadius^2-(v_centered.^2+u_centered.^2);
    % Restrict the transform to pixels projected onto the visible solar disk.
    validMask = z_sq >= 0 & isfinite(data);
    z_heeq(validMask) = sqrt(z_sq(validMask));
    % Convert valid projected coordinates to spherical longitude and latitude.
    phi_trans(validMask) = atan(v_centered(validMask)./sqrt(z_heeq(validMask).^2 + u_centered(validMask).^2));
    theta_trans(validMask) = atan2(u_centered(validMask), z_heeq(validMask));
    phi_map = round(1 + (phi_trans(validMask) + pi/2)./pi .*(phi_steps - 1));
    theta_map = round(1 + (theta_trans(validMask) + pi/2)./pi .*(theta_steps - 1));
    
    phi_map = min(max(phi_map, 1), phi_steps);
    theta_map = min(max(theta_map, 1), theta_steps);
    
    linearIdx = sub2ind([phi_steps, theta_steps], phi_map, theta_map);
    
    map = accumarray(linearIdx(:), data(validMask), [phi_steps * theta_steps, 1], @sum, 0);
    map_count = accumarray(linearIdx(:), 1, [phi_steps * theta_steps, 1], @sum, 0);
    
    map = reshape(map, phi_steps, theta_steps);
    map_count = reshape(map_count, phi_steps, theta_steps);


    % Optimisation: maps missing data as it goes and normalises the amount of
    % plots per space as this will reduce plotting lag. 
    
    % max(1,map_count) when doing the map normalisation as this avoids dividing
    % by zero errors.
    map_norm = map./max(1,map_count);
    
    mask = (map_norm == 0);
    map_norm = regionfill(map_norm, mask);
end








