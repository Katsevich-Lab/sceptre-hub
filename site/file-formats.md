---
title: Overview
---

Many SCEPTRE analyses can share one Perturb-seq data file. Each uses the file’s `dataset_id`.

[Data file](#data) · [Analysis folder](#analysis)

```{=html}
<script>
// Earlier combined previews linked directly to collapsible panels on this page.
const previousPanel = location.hash.match(/^#(data|analysis)-(reading|writing|validation)$/);
if (previousPanel) {
  const [, format, topic] = previousPanel;
  location.replace(topic === "validation" ? "validation.html#" + format
    : "reading-and-writing.html#" + format + "-" + topic);
}
</script>
```
