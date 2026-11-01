install_data(['aeroacoustics.py',
              'set_ffd_design_var.py',
              'fsi_computation.py',
              'SU2_CFD.py'],
             install_dir: join_paths(get_option('bindir')))

install_data(['FSI_tools/__init__.py',
              'FSI_tools/FSIInterface.py',
              'FSI_tools/FSI_config.py'],
	      install_dir: join_paths(get_option('bindir'), 'FSI_tools'))

install_data(['SU2_Nastran/__init__.py',
              'SU2_Nastran/pysu2_nastran.py',
              'SU2_Nastran/test_pysu2_nastran.py'],
        install_dir: join_paths(get_option('bindir'), 'SU2_Nastran'))

install_subdir(['../externals/FADO'], install_dir: get_option('bindir'))
