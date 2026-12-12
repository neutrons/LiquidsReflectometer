"""
Example usage of the Direct_Beam class
"""

import numpy as np

from direct_beam_maker import Direct_Beam

db = Direct_Beam()

# Example usage
db.savepath = '/SNS/users/esw/reduction_test//'  # Set the directory where you want to save the output
db.NEXUSpath = '/SNS/REF_L/IPTS-36897/nexus/'  # Set the path to your Nexus file
db.Chop2_cut_fn = [2.077, -16818.0]
db.DTCcut = 1.25
db.DTCcut_config1 = 1.8
#DB_out = db.create_db(run_list=[226473,226474,226475,226476], save_name='direct_beam_test.dat',
#                      plot=True)

run_list = np.arange(225318,225321+1)
run_list = [266559]
DB_out = db.create_db(run_list=run_list, save_name='DB_A1.dat',
                      plot=True, flip_atten=True)
