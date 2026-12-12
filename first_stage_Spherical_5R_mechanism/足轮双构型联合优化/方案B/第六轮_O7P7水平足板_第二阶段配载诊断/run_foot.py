from hp_load import *
with n.free_roll_model():
    for pack in sys.argv[1:]:
        execute_foot(pack)
