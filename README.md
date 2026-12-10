# Seqtometry Studio

A standalone desktop app for scoring gene signatures and gating single cells in expression data. Start with raw 10x counts, a cell-by-gene CSV or TSV, or a saved Studio project. The desktop app, command line and MCP server use the same scoring engine.

## Watch Seqtometry In Depth

<a href="https://linuxfold.github.io/seqtometry/"><img src="docs/media/seqtometry-in-depth.jpg" width="480" alt="Watch Seqtometry In Depth, a narrated video"></a>

[Play the narrated video (2:55)](https://linuxfold.github.io/seqtometry/) for a walkthrough of quality control, imputation, signature scoring, and sequential gating.

## Install with your agent

Copy this prompt into an agent that can install software on your computer.

> Install the latest stable Seqtometry Studio release from https://github.com/linuxfold/seqtometry/releases/latest for my operating system and CPU. Use the prebuilt download and the installation guide at https://github.com/linuxfold/seqtometry/blob/main/INSTALL.md. Verify the archive and the release’s test script against SHA256SUMS before using either. Install in my user account, preserve any existing versions, and test the installed copy: check its version and agent schema, score the example cells, save and reopen a gate, and verify its members. Run the desktop check if a display is available. Tell me the installed path, version, and which checks passed.

Version 0.1.0 has downloads for **macOS on Apple Silicon**, **Windows x64**, and **Linux x64 and ARM64**. The same executable runs the desktop app, CLI, and agent interface. [Latest release](https://github.com/linuxfold/seqtometry/releases/latest) · [Installation guide](INSTALL.md) · [Desktop workflows](crates/seqtometry-studio/README.md) · [Agent and MCP interface](crates/seqtometry-studio/AGENT_API.md)

## Work with a sample

1. Use **File → Open samples…** for prepared matrices and projects, or **File → Open 10x folder…** to configure QC, normalization and MAGIC. **Help → Open example cells** opens a sample immediately.
2. Select signatures on the graph axes. Draw a gate, name it, and select it in the sample tree to analyze its cells. The tree reports cell counts and the percentage of the immediate parent.
3. Choose **3D** beside the population name to rotate three signature scores. Draw a rectangle or polygon directly on the cloud, optionally limit its depth, then name and save the gate. Switch back to **2D** to see the original axes. Save a self-contained `.seqstudio` project to return to the population later or share it with an agent.

The included signature bank carries its own source and licensing information. [Data and software notices](crates/seqtometry-studio/assets/NOTICE.txt)
