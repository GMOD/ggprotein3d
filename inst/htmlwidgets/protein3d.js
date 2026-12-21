// Shows a protein3d view in JBrowse Web, in an iframe: the session spec
// rides in the link's fragment, which no server reads
HTMLWidgets.widget({
  name: 'protein3d',
  type: 'output',
  factory: function (el) {
    var frame = document.createElement('iframe')
    frame.style.border = '0'
    frame.style.width = '100%'
    frame.style.height = '100%'
    frame.setAttribute('allow', 'clipboard-write; fullscreen')
    el.appendChild(frame)
    return {
      renderValue: function (x) {
        frame.src = x.url
      },
      resize: function () {},
    }
  },
})
