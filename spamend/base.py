"""Encoder-only gated extension of a pinned official INSPIRE GAT model."""
import copy
import importlib.util
from pathlib import Path
import sys
import types

import numpy as np
import torch
from torch import nn
from torch.nn import functional as F


def official_modules(vendor):
    # Load the reviewed model files without the package's plotting/preprocessing imports.
    package = types.ModuleType('INSPIRE')
    package.__path__ = [str(Path(vendor) / 'INSPIRE')]
    sys.modules['_spamend_backend'] = package
    result = []
    for name in ('networks', 'model'):
        spec = importlib.util.spec_from_file_location('_spamend_backend.'+name, Path(package.__path__[0])/(name+'.py'))
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
        result.append(module)
    return result


class DualEncoder(nn.Module):
    """Common branch plus one measured-panel branch per section, then spatial GAT."""
    def __init__(self, original, networks, panels, common_dim, width=64):
        super().__init__()
        self.original = copy.deepcopy(original)
        self.shared = nn.Sequential(nn.Linear(common_dim, width), nn.ELU(), nn.LayerNorm(width))
        self.measured = nn.ModuleList([nn.Sequential(nn.Linear(x.shape[1], width), nn.ELU(),
                                                   nn.LayerNorm(width)) for x in panels])
        self.gate = nn.Linear(2*width, width)
        nn.init.zeros_(self.gate.weight)
        nn.init.zeros_(self.gate.bias)
        self.original.encoder_layer1 = networks.GATMultiHead(width, 512, n_heads=1, concat_heads=True)
        for i, x in enumerate(panels):
            self.register_buffer('panel_'+str(i), torch.as_tensor(x, dtype=torch.float32))
        self.last_gates = {}

    def forward(self, graphs, features, slice_labels):
        zs, betas, alphas, recon = {}, {}, {}, {}
        for i in range(len(features)):
            shared = self.shared(features[i])
            measured = self.measured[i](getattr(self, 'panel_'+str(i)))
            gate = torch.sigmoid(self.gate(torch.cat([shared, measured], dim=1)))
            fused = gate*shared + (1-gate)*measured
            zs[i] = self.original.encoder(graphs[i], fused)
            section = self.original.slice_emb(slice_labels[i])
            betas[i], alpha = self.original.deconvolutioner(zs[i], section)
            alphas[i] = torch.clamp(alpha, -0.1, 0.1)
            recon[i] = self.original.decoder(graphs[i], zs[i], section)
            self.last_gates[i] = gate.detach()
        return zs, betas, alphas, recon, self.original.get_basis(), self.original.gamma


def build_model(official, networks, inputs, panels, mode, steps, seed):
    model = official.Model_GAT(inputs, n_spatial_factors=20, n_training_steps=steps,
                               hidden_dims=[512,32], seed=seed)
    if mode != 'original':
        # Reset only extension RNG. All dual variants receive identical initialization.
        torch.manual_seed(seed+4600)
        torch.cuda.manual_seed_all(seed+4600)
        model.net = DualEncoder(model.net, networks, panels, inputs[0].n_vars).to(model.device)
        model.optimizer_net = torch.optim.Adamax(model.net.parameters(), lr=model.lr,
                                                 weight_decay=model.weight_decay)
    model.net.eval()
    return model


def results(model):
    model.net.eval()
    with torch.no_grad():
        zs, betas, _, _, basis, _ = model.net(model.adj_matrix_dict, model.node_feats_dict, model.slice_label_dict)
    result = {'z'+str(i):z.cpu().numpy() for i,z in zs.items()}
    result.update({'beta'+str(i):v.cpu().numpy() for i,v in betas.items()})
    result['basis'] = basis.cpu().numpy()
    if isinstance(model.net, DualEncoder):
        result.update({'gate'+str(i):v.cpu().numpy() for i,v in model.net.last_gates.items()})
    if not all(np.isfinite(v).all() for v in result.values()):
        raise FloatingPointError('Non-finite model output')
    return result
