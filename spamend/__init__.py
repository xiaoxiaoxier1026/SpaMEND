"""SpaMEND for paired spatial count matrices."""
from .api import fit, transfer, prepare_backend
__version__ = "0.3.0"

from .workflow import inspect_pair, field_graph, integrate, map_labels, joint_pca, map_values
from .visium import read_visium, read_section, add_annotations, make_panels
