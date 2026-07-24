When running this pipeline, you need to set conda's channel priority to flexible.

`conda config --set channel_priority flexible`

This is due to the jellyfish steps where I want to use a specific version of jellyfish which violates the strict channel priority.