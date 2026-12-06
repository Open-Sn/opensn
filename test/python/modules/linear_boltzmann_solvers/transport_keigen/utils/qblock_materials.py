from mpi4py import MPI
size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.xs import PointwiseXS

xss = []
xss.append(PointwiseXS())
xss[0].LoadFromOpenSn("../../../../assets/xs/xs_water_g2.xs")
xss.append(PointwiseXS())
xss[1].LoadFromOpenSn("../../../../assets/xs/xs_fuel_g2.xs")
num_groups = xss[0].num_groups

# Create materials
xs_map = []
for m in range(len(xss)):
    xs_map.append({"block_ids": [m], "xs": xss[m]})
