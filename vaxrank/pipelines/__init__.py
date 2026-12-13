# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Optional curated input-preparation pipelines for Vaxrank.

Tucked cleanly in its own subpackage so core Vaxrank stays focused on
neoantigen ranking and vaccine construct design, while offering an improved
end-to-end OpenVax pipeline (DNA alignment, somatic SNVs/indels, matched
germline calling, somatic SVs via Manta/DELLY/Sniffles2, chimeric STAR RNA,
Arriba fusions, Hartwig LILAC + MHC-BAF, T1K RNA, and Kallisto/Salmon linear
TPM) runnable remotely via ``runplz`` (CPU-only) or locally.
"""

from .assemble import (
    AssembledVaxrankInputs,
    assemble_vaxrank_inputs,
    discover_pipeline_outputs,
)
from .planner import (
    PipelineInputs,
    PipelinePlan,
    PipelineStage,
    build_pipeline_plan,
    tool_inputs_satisfied,
)
from .registry import (
    PIPELINE_PRESETS,
    PIPELINE_TOOLS,
    TOOL_RESOURCE_URLS,
    VALID_GENOME_BUILDS,
    VALID_PIPELINE_BACKENDS,
    VAXRANK_INPUT_TARGETS,
    PipelinePreset,
    PipelineToolSpec,
    get_pipeline_preset,
    get_pipeline_tool,
    list_pipeline_presets,
    list_pipeline_tools,
)
from .runner import (
    PipelineRunResult,
    build_pipeline_command,
    render_runplz_script,
    run_pipeline,
)

__all__ = [
    "PIPELINE_PRESETS",
    "PIPELINE_TOOLS",
    "TOOL_RESOURCE_URLS",
    "VALID_GENOME_BUILDS",
    "VALID_PIPELINE_BACKENDS",
    "VAXRANK_INPUT_TARGETS",
    "AssembledVaxrankInputs",
    "PipelineInputs",
    "PipelinePlan",
    "PipelinePreset",
    "PipelineRunResult",
    "PipelineStage",
    "PipelineToolSpec",
    "assemble_vaxrank_inputs",
    "build_pipeline_command",
    "build_pipeline_plan",
    "discover_pipeline_outputs",
    "get_pipeline_preset",
    "get_pipeline_tool",
    "list_pipeline_presets",
    "list_pipeline_tools",
    "render_runplz_script",
    "run_pipeline",
    "tool_inputs_satisfied",
]
