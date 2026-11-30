-- Mark printed transcripts in the static page, including for readers without JS.
function CodeBlock(block)
  if block.classes:includes("text") then
    local label = pandoc.Div({pandoc.Plain({pandoc.Str("Console output")})},
                             pandoc.Attr("", {"transcript-heading"}))
    return pandoc.Div({label, block}, pandoc.Attr("", {"console-transcript"}))
  end
end
