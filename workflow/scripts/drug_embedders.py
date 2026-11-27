import numpy as np
import torch
from transformers import pipeline


class Small_Molecule_Embbder:
    """
    A simple wrapper class for the creation of small molecule embeddings from
    SMILES strings.

    Allows one to pass in a HuggingFace model name for compound embedding.
    The default model is ChemBERTa:
    https://arxiv.org/abs/2010.09885
    """

    def __init__(
        self,
        model: str = "seyonec/ChemBERTa-zinc-base-v1",
        readout: str = "mean",
    ):
        """
        Initialize the embedder by downloading the HuggingFace model.

        Also lets one specify how to summarize the full sequence.
        """
        self.model = pipeline(task="feature-extraction", model=model)
        assert readout in [
            "mean",
            "median",
            "full",
        ], "readout method must be one of ['mean','median','full']"
        self.readout = readout

    def embed_molecule(self, mol_SMILES: str):
        """Construct a molecule embedding and sequence-wise readout."""
        res = self.model(mol_SMILES, return_tensors=True)

        res = res.numpy().squeeze()
        if self.readout == "mean":
            emb = np.mean(res, axis=0)
        elif self.readout == "median":
            emb = np.median(res, axis=0)
        else:
            emb = res
        return emb


class ADC_Embedder:
    """
    A wrapper to embed antibody-drug conjugates using foundation models.

    Requires one to specify which small-molecule and antibody models to use.
    """

    def __init__(
        self,
        small_mol_model: str = "seyonec/ChemBERTa-zinc-base-v1",
        antibody_model: str = "alchemab/antiberta2",
        join_ab_sequences: bool = False,
        small_mol_readout: str = "mean",
        antibody_readout: str = "mean",
    ):
        assert small_mol_readout in [
            "mean",
            "median",
        ], "small_mol_readout must be in ['mean','median']"
        assert antibody_readout in [
            "mean",
            "median",
        ], "antibody_readout must be in ['mean','median']"
        self.small_mol_model = pipeline(
            task="feature-extraction", model=small_mol_model
        )
        self.antibody_model = pipeline(task="feature-extraction", model=antibody_model)
        self.join_ab_sequences = join_ab_sequences

        self.small_mol_readout = small_mol_readout
        self.antibody_readout = antibody_readout

    def _extend_roformer_positions(self, sequence: str) -> None:
        model = self.antibody_model.model
        if model.config.model_type != "roformer":
            return

        tokens = self.antibody_model.tokenizer(
            sequence, add_special_tokens=True, truncation=False
        )["input_ids"]
        positions = model.encoder.embed_positions
        if len(tokens) <= positions.num_embeddings:
            return

        # AntiBERTa2 uses fixed sinusoidal rotary positions. Extend the same
        # table for full chain pairs without changing existing rows or weights.
        extended = type(positions)(len(tokens), positions.embedding_dim)
        weights = extended.create_weight().to(positions.weight)
        with torch.no_grad():
            weights[: positions.num_embeddings].copy_(positions.weight)
        extended.weight = torch.nn.Parameter(weights, requires_grad=False)
        model.encoder.embed_positions = extended

    def embed_single_chain(
        self,
        antibody_sequence: str,
        expand_antibody: bool = False,
    ):
        if expand_antibody:
            antibody_sequence = " ".join(antibody_sequence)

        self._extend_roformer_positions(antibody_sequence)
        res = self.antibody_model(antibody_sequence, return_tensors=True)

        res = res.numpy().squeeze()
        if self.antibody_readout == "mean":
            emb = np.mean(res, axis=0)
        elif self.antibody_readout == "median":
            emb = np.median(res, axis=0)
        else:
            emb = res
        return emb

    def embed_antibody_chains(
        self,
        heavy_chain: str,
        light_chain: str,
        expand_chains: bool = True,
    ):
        if expand_chains:
            heavy_chain = " ".join(heavy_chain)
            light_chain = " ".join(light_chain)

        if self.join_ab_sequences:
            joint_seq = heavy_chain + " [SEP] " + light_chain
            emb = self.embed_single_chain(joint_seq)
            return emb

        hc_emb = self.embed_single_chain(heavy_chain)
        lc_emb = self.embed_single_chain(light_chain)
        return hc_emb, lc_emb

    def embed_small_molecule(self, mol_SMILES: str):
        res = self.small_mol_model(mol_SMILES, return_tensors=True)

        res = res.numpy().squeeze()
        if self.small_mol_readout == "mean":
            emb = np.mean(res, axis=0)
        elif self.small_mol_readout == "median":
            emb = np.median(res, axis=0)
        else:
            emb = res
        return emb

    def embed_adc(
        self,
        heavy_chain: str,
        light_chain: str,
        mol_SMILES: str,
        expand_chains: bool = True,
    ):
        ab_embs = self.embed_antibody_chains(
            heavy_chain,
            light_chain,
            expand_chains=expand_chains,
        )
        mol_embs = self.embed_small_molecule(mol_SMILES)
        return ab_embs, mol_embs
