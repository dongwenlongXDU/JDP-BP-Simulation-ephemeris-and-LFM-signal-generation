JDP-BP | Simulation ephemeris and LFM signal generation

new_geo_1230.txt is the STK ephemeris used for the original 5 s simulation
in Fig. 8. Its columns are elapsed time (s), ECEF position (m), and velocity
components (m/s). The simulation starts at row 8170 (8169 s).

In MATLAB, set this folder as the current folder and run:

    main_datagen_pulse_lfm_wb_0624

The script writes figure8_input.mat with the simulated single-channel LFM
baseband data and receiver positions. 