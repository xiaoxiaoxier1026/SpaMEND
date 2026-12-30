"""SpaMEND for paired spatial count matrices."""
from .api import fit, transfer, prepare_backend
__version__ = "0.2.0"

from .workflow import inspect_pair, field_graph, integrate, map_labels, joint_pca, map_values
