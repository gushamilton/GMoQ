-- Resolve the index after pre-render. A Quarto include shortcode is resolved
-- before pre-render and would require committing a generated include on day one.
function RawBlock(block)
  if block.format == "html" and block.text:match("^%s*<!%-%- cookbook%-model%-index %-%->%s*$") then
    local path = pandoc.path.join({pandoc.path.directory(PANDOC_SCRIPT_FILE),
                                  "..", "_includes", "model-index.html"})
    local file = assert(io.open(path, "r"), "Missing generated model index: run quarto render on the project")
    local html = file:read("*a")
    file:close()
    return pandoc.RawBlock("html", html)
  end
end
