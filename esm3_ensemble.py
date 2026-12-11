import torch
import numpy as np
import py3Dmol
from biotite.database import rcsb
import biotite.sequence.io.fasta as fasta
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
# from huggingface_hub import login
from huggingface_hub import login
from esm.models.esm3 import ESM3
from esm.sdk import client
from esm.sdk.api import ESM3InferenceClient, ESMProtein, GenerationConfig
from esm.utils.structure.protein_chain import ProteinChain
import os

# API key from huggingface hub, make one with "Read" permission.
# Hugging Face User Access Token
login(token = 'hf_...')
# This will download the model weights and instantiate the model on your machine.
model: ESM3InferenceClient = ESM3.from_pretrained("esm3-open").to("cuda") # or "cpu"

# Set selected reference PDB file path
pdb_dir = './data/2M6L_A_frame_12.pdb'
pdb_id = '2M6L'
chain_id = 'A'
# Load from a local pdb file by passing its path
# Create a protein using a pdb format file
protein_chain = ProteinChain.from_pdb(pdb_dir, chain_id = chain_id, id = pdb_id)
protein = ESMProtein.from_protein_chain(protein_chain)
# The number of sample to 100
n_samp = 100
# Inverse Fold Prompt (Fully masked sequence track, only use coordinates to predict sequence)
protein_if_prompt = ESMProtein(coordinates = protein.coordinates)
# Construct a `GenerationConfig` object that specifies the decoding parameters that we want to use
if_generation_config = GenerationConfig(
    track = 'sequence', # We want ESM3 to generate tokens for the sequence track
    num_steps = len(protein.sequence) // 2, # Use num(mask tokens) // 2 steps to decode the coordinate
    temperature = 0.5 # use 'temperature' of 0.5 to control the randomness of the decoding process
)
# Generate 100 inverse fold sequences
fa =[]
for i in range(n_samp):
    if_out = model.generate(protein_if_prompt, if_generation_config)
    seq_id = 'sampled_seq_' + str(i+1)
    seq_tmp = SeqRecord(Seq(if_out.sequence), id = seq_id, description = '')
    fa.append(seq_tmp)
# Save inverse fold sequences as fasta
output_filename = './data/2M6L_IF_seq_100_temp_0.5.fasta'
with open(output_filename, "w") as output_handle:
    SeqIO.write(fa, output_handle, 'fasta')
################################################################################################
# Predict alternative conformation from inverse fold sequence
# Create a 2D tensor size (37, 3) filled with NaN values
shape = (37, 3)
nan_tensor = torch.full(shape, torch.nan)
# Read IF sequences
fa = list(SeqIO.parse(output_filename, 'fasta'))
for i in range(len(fa)):
    # Create an empty 3D tensor size (len(protein.sequence), 37, 3)
    coord_size = (len(protein.sequence), 37, 3)
    coord_masked = torch.empty(coord_size)
    # Mask coordinate of input prompt for alternative conformation prediction
    # 'n_masked' count the number of masked AA
    n_masked = 0
    for j in range(len(protein.sequence)):
        # If AA at j-th index-position in the i-th inverse fold sequence same as the reference pdb
        # We keep that AA coordinate from reference pdb as the partial structure information
        if protein.sequence[j] == str(fa[i].seq)[j]:
            coord_masked[j,:,:] = protein.coordinates[j,:,:]
        # If AA at j-th index-position in the i-th inverse fold sequence differs to the reference pdb
        # We mask that AA coordinate with a nan tensor with shape (37, 3)
        else:
            coord_masked[j,:,:] = nan_tensor
            n_masked = n_masked + 1
    # set generation_config
    structure_generation_config = GenerationConfig(
        track = "structure",  # We want ESM3 to generate tokens for the coordinates track
        num_steps = n_masked // 2, # Use num(mask tokens) // 2 steps to decode the coordinate
        temperature = 0.5 # use 'temperature' of 0.5 to control the randomness of the decoding process
        )
    # Set input prompt
    protein_prompt = ESMProtein(sequence = str(fa[i].seq), # Use the full inverse fold sequence
                                coordinates = coord_masked # and partial coordinate from reference pdb
                               )
    # Genetate structure 
    protein_generation = model.generate(protein_prompt, structure_generation_config)
    # Save output pdb
    fn = './data/2M6L_esm3_100_temp_0.5_pdbs/' + fa[i].id + '.pdb'
    protein_generation.to_pdb(fn)

